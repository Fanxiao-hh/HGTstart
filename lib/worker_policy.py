"""Worker-local CPU advice, Step 1 progress, and bounded tail assistance."""
import copy
import fcntl
import json
import math
import os
from pathlib import Path
import time
import tempfile
from contextlib import contextmanager


def budget(request=None):
    limits = [int(request)] if request is not None else []
    for name in ('SLURM_CPUS_PER_TASK', 'PBS_NUM_PPN', 'LSB_DJOB_NUMPROC'):
        value = os.environ.get(name, '')
        if value.isdigit() and int(value):
            limits.append(int(value))
            break
    if hasattr(os, 'sched_getaffinity'):
        limits.append(len(os.sched_getaffinity(0)))
    limits.append(os.cpu_count() or 1)
    if min(limits) < 1:
        raise ValueError('CPUs per worker must be positive')
    return min(limits)


def plans(cpus, tasks=None, memory=None, per_job=None, tree=''):
    """memory and per_job use GiB of usable worker memory and peak job RSS."""
    if cpus < 1 or (tasks is not None and tasks < 1):
        raise ValueError('Invalid worker budget')
    if (memory is None) != (per_job is None):
        raise ValueError('Specify both memory and per-job memory')
    limit = min(cpus, tasks or cpus)
    if memory is not None:
        if not (math.isfinite(memory) and math.isfinite(per_job)):
            raise ValueError('Memory values must be finite')
        if not 0 < per_job <= memory:
            raise ValueError('Insufficient memory for one job')
        limit = min(limit, int(memory // per_job))
    wide = 'iqtree' in tree.lower().replace('-', '')
    choices = []
    for label, target in [('balanced', min(limit, max(1, cpus // (4 if wide else 2)))),
                          ('few-jobs', 1), ('many-jobs', limit)]:
        pair = (cpus // target, target)
        if not any(pair == (x['th'], x['pj']) for x in choices):
            choices.append(dict(strategy=label, th=pair[0], pj=pair[1], cpus=pair[0]*pair[1]))
    return choices


def advise(args, data):
    cpus = budget(getattr(args, 'case_cpus', None))
    sizes = [int(r['features'][1]) for r in data['case_schedule']['predictions']]
    tasks = sorted(sizes)[len(sizes)//2] if sizes else None
    rows = plans(cpus, tasks, tree=str(getattr(args, 'tbt', '')))
    return 'strategy\tth\tpj\tcpu_product\n' + ''.join(
        '{strategy}\t{th}\t{pj}\t{cpus}\n'.format(**r) for r in rows)


def save(path, row):
    path.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.NamedTemporaryFile('w', dir=path.parent, delete=False) as out:
        json.dump(row, out)
    os.replace(out.name, path)


def read(path):
    try:
        return json.loads(path.read_text())
    except (ValueError, OSError):
        return None


def valid_count(value, minimum=0):
    return type(value) is int and minimum <= value <= 2**63 - 1


def valid_time(value):
    return type(value) in (int, float) and 0 <= value < 1e20


def running(root, cid):
    try:
        return (root/'.progress/step1'/('case%d' % cid)).read_text().strip() == 'RUNNING'
    except OSError:
        return False


class Progress:
    """One writer per primary. Event stamps are not process heartbeats."""
    def __init__(self, root, cid, data, args):
        self.path = root/'case_commands/live'/('%d.json' % cid)
        schedule = data.get('case_schedule', {})
        preds = schedule.get('predictions', [])
        pred = preds[cid-1] if len(preds) >= cid else {}
        self.row = dict(case=cid, started=time.time(), families=len(data['cases'][cid-1]),
                        projected=pred.get('projected_seconds'), th=args.th, pj=args.pj,
                        workers=pred.get('workers', 1), phase='prepare', finished_families=0)
        self.limit = (data.get('tail_helpers', 0) if self.row['families'] == 1
                      and getattr(args, 'sst', '') == 'mmseqs' else 0)
        self.path_offer = self.path.parent.parent/'offers'/self.path.name
        self.last = 0
        self.update(force=True)

    def update(self, force=False, **values):
        self.row.update(values)
        now = time.time()
        if not force and now - self.last < 30:
            return
        self.last = now
        self.row['updated'] = now
        try:
            save(self.path, self.row)
            if self.limit and self.row.get('available', 0) >= 24:
                save(self.path_offer, self.row)
            elif self.limit:
                self.path_offer.unlink(missing_ok=True)
        except OSError:
            pass  # Diagnostics cannot invalidate a scientific checkpoint.

    def close(self):
        if self.limit:
            try:
                self.path_offer.unlink(missing_ok=True)
            except OSError:
                pass


def snapshot(root, now=None):
    now = time.time() if now is None else now
    rows = []
    for p in (root/'case_commands/live').glob('*.json'):
        if not p.stem.isdigit() or not running(root, int(p.stem)):
            continue
        row = read(p)
        if not isinstance(row, dict) or row.get('case') != int(p.stem) or not {'started','updated','projected','families','finished_families','phase'} <= row.keys():
            continue
        if not (valid_time(row['updated']) and valid_time(row['started'])
                and (row['projected'] is None or valid_time(row['projected']))
                and valid_count(row['families']) and valid_count(row['finished_families'])
                and isinstance(row['phase'], str)):
            continue
        age = max(0, int(now - row['updated']))
        elapsed = max(0, int(now - row['started']))
        slow = bool(row['projected'] and elapsed > 1.5 * row['projected'])
        rows.append(dict(row, elapsed_seconds=elapsed, last_event_seconds=age,
                         over_projection=slow, activity_unverified=age > 300))
    return sorted(rows, key=lambda x: -x['elapsed_seconds'])


@contextmanager
def lease(root, data, own, args):
    """Consider one active MMseqs singleton. No scheduler or background polling."""
    limit = min(8, data.get('tail_helpers', 0))
    directory = root/'case_commands'
    candidates = []
    if limit and 'query_orthology' in data and args.sst == 'mmseqs':
        for p in (directory/'offers').glob('*.json'):
            r = read(p)
            if not isinstance(r, dict) or not p.stem.isdigit() or not {'available', 'workers'} <= r.keys():
                continue
            if not (valid_count(r['workers'], 1) and valid_count(r['available'], 24)
                    and valid_time(r.get('updated'))):
                continue
            cid = int(p.stem)
            if (cid == own or not 1 <= cid <= data['case_n'] or r.get('case') != cid
                    or len(data['cases'][cid-1]) != 1 or r.get('phase') != 'units'
                    or (args.th, args.pj) != (r.get('th'), r.get('pj'))
                    or not 0 <= time.time()-r.get('updated', 0) < 300):
                continue
            room = min(limit, r['available']//12 - r['workers'])
            if room > 0:
                candidates.append((-r['available']/r['workers'], cid, room, p, r))
    for _, cid, room, path, row in sorted(candidates):
        if not running(root, cid):
            continue
        for i in range(room):
            with (path.parent/('%d.%d.lock' % (cid, i))).open('a') as f:
                try:
                    fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                if read(path) != row or not running(root, cid):
                    break
                # An old RUNNING receipt after e.g. SIGKILL is insufficient.
                try:
                    with (root/'.hgtstart6'/('case%d.lock' % cid)).open('r') as owner:
                        fcntl.flock(owner, fcntl.LOCK_SH | fcntl.LOCK_NB)
                    break
                except FileNotFoundError:
                    break
                except BlockingIOError:
                    pass
                save(directory/'assisted'/('%d.json' % cid), dict(source=own, at=time.time()))
                save(directory/'lent'/('%d.json' % own), dict(target=cid, at=time.time()))
                yield cid
                return
    yield None


def assignments(root, data, args, helper):
    if not args.case_id:
        for cid in range(1, data['case_n']+1):
            yield args, cid, helper
        return
    yield args, args.case_id, helper
    end = os.environ.get('SLURM_JOB_END_TIME', '')
    if (end.isdigit() and int(end)-time.time() < 600):
        return
    if (helper or not data.get('tail_helpers') or args.step != '1'
            or data['max_active_cases'] < len(data['case_schedule']['workers'])):
        return
    with lease(root, data, args.case_id, args) as cid:
        if cid:
            worker = copy.copy(args)
            worker.case_id = cid
            worker.unit_worker = True
            print('[step1] finished case %d, lending this worker to case %d' %
                  (args.case_id, cid), flush=True)
            yield worker, cid, True


def scan_index(path, owners, pending):
    """Index adjacent byte ranges; only a claimed unit needs a scratch table."""
    index = {}
    if path.is_file():
        with path.open('rb') as src:
            start = 0
            for line in src:
                end = start + len(line)
                if line.strip() and not line.startswith(b'#'):
                    unit = owners.get(line.split(None, 3)[2].decode())
                    if unit in pending:
                        spans = index.setdefault(unit, [])
                        if spans and spans[-1][1] == start:
                            spans[-1][1] = end
                        else:
                            spans.append([start, end])
                start = end
    return index


def materialize(path, target, spans):
    with target.open('wb') as out:
        if spans:
            with path.open('rb') as src:
                for start, end in spans:
                    src.seek(start)
                    left = end-start
                    while left:
                        piece = src.read(min(left, 1048576))
                        if not piece:
                            raise IOError('Truncated domain scan')
                        out.write(piece)
                        left -= len(piece)


def claims(directory, pending, helper):
    """Skip contention on pass one. Only the primary waits for stragglers."""
    deferred = []
    for batch, flags in ((pending, fcntl.LOCK_EX | fcntl.LOCK_NB),
                         (deferred, fcntl.LOCK_EX)):
        for i in batch:
            checkpoint = directory/str(i)/'outputs.json'
            if checkpoint.is_file():
                yield i, False
                continue
            # Keep the inode stable while waiters may still have it open.
            with (directory/('.claim_%d.lock' % i)).open('a') as lock:
                try:
                    fcntl.flock(lock, flags)
                except BlockingIOError:
                    if not helper:
                        deferred.append(i)
                    continue
                yield i, not checkpoint.is_file()
