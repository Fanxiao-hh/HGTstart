#!/usr/bin/env python3
"""caller_steps — shared step 1-4 orchestration for the four callers (orchestrates blocks only, carries no compute).

Unified greedy logic (identical across the four callers; only the gene range of the split differs):
  step0 = global preprocess: split (QID + filesdir) + annotate (OMAmer -> hog.tsv)
        + coregene (BUSCO -> COREids)   [--case-id skips these three]
        + grouping (--clust + in-group mmseqs subdivision -> g<gid>/groups.tsv +
        QID col8 rep / col9 represent)   [case-shardable]
  step1 = buildhog (hmmscan + scandb per HOG group, case-shardable)
  step2 = EX search for subgroup representatives + their step1 scandb -> tree -> tree copy
        MMseqs: per representative; DIAMOND: shared phylum buckets in batches
  step3 = inferHGT (HGT inference, case-shardable per tree)
  step4 = codonUsage (+ compare + intron); merges split step1/2/3 first, then distributes per species

--case / --case-id shard only step1/2/3. The atomic shard unit: step1 shards by
HOG group (one scandb per group). step2/3 shard by subgroup (one tree per
subgroup = one rep gene) when standalone (--step 2/3, step1 already globally
DONE), but by HOG group when chained after step1 in the same case (--step 123/12)
so they inherit this case's scandb/trees. step0 and step4 are global. Parallelism
lives in the caller (-pj controls how many units run concurrently).

Global vs sharded is decided by memory per process, not by "it loads a library":
  annotate (OMAmer, omamerdb.h5 ~9.4GB -> ~14GB RSS/process) MUST stay global
    (2 processes = 28GB; 48 = 672GB, over one node) and scales via -th threads only.
  hmmscan (Pfam.hmm ~1.3GB -> ~1.3-2GB RSS/process) IS sharded per case inside step1:
    each case scans only its own HOG groups' sequences, so a 48-core/376GB node runs
    48 cases at ~62-96GB. This is what lets step1 use the whole cluster.
"""
import donor_policy
import contextlib
import copy
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import storage_cleanup
import ex_families
import ex_step2
import member_artifacts
import case_pipeline
from fixformat import ensure_standard, expand_list_files  # re-exported for the callers
from genomic_context import read_merged_gene_locations, coding_flank_proteins, FLANK_LOCUS_POLICY
from hgt_context_filter import positive_flank_n
def auto_cores():
    """每节点资源自动检测 (Fan Laoshi 2026-11): LSF/SLURM/PBS 环境变量优先,
    否则本机 CPU 数。供 -th -1 与 --max-slots -1 使用 (在计算节点运行时解析)。"""
    for env in ("SLURM_CPUS_PER_TASK", "LSB_DJOB_NUMPROC", "PBS_NUM_PPN"):
        v = os.environ.get(env)
        if v:
            try:
                n = int(str(v).split("(")[0].split("x")[0].split(",")[0])
                if n >= 1:
                    return n
            except ValueError:
                pass
    try:
        return max(1, os.cpu_count() or 1)
    except Exception:
        return 1

from taxonomy import load_lineage_index, resolve_lineage  # shared taxdump -> BUSCO lineage
from thresholds import nonnegative_threshold, percentage_threshold  # caller argparse types

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BLOCKS = os.path.join(BASE_DIR, 'blocks')


def block(name):
    return os.path.join(BLOCKS, name)


def orphan_and_au_options(parser):
    """Opt-in Step 2 extensions (default off, 100% backward compatible)."""
    import orphan_ai
    import au_test
    orphan_ai.add_cli_options(parser)
    au_test.add_cli_options(parser)


def find_tool(name):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lib"))
    from vendor_tools import find_tool as bundled_tool
    return bundled_tool(name, root=BASE_DIR)


_QUIET_LOG = None  # module-level: set to the open log file object when -quiet
_COMMAND_STDOUT = None  # preserve submission-command output when progress is quiet


_storage_lock_fds = ()


def run(cmd, allow_fail=False):
    print('[RUN] ' + ' '.join(cmd))
    if _QUIET_LOG is not None:
        r = subprocess.run(cmd, stdout=_QUIET_LOG, pass_fds=_storage_lock_fds)
    else:
        r = subprocess.run(cmd, pass_fds=_storage_lock_fds)
    if r.returncode != 0 and not allow_fail:
        print('[ERR] command failed: %s' % ' '.join(cmd), file=sys.stderr)
        sys.exit(r.returncode)
    return r.returncode


def setup_quiet(args):
    """-quiet: append progress to hgtstart.log (hgtstart.caseN.log for a shard).

    Both the caller's own prints and subprocess (block) output are redirected to
    the log; stderr stays attached to the terminal so errors/warnings stay visible.
    Must be called AFTER args.workdir is resolved and created.
    """
    global _QUIET_LOG, _COMMAND_STDOUT
    if getattr(args, 'quiet', False):
        _COMMAND_STDOUT = sys.stdout
        case_id = getattr(args, 'case_id', 0) or 0
        step2_part = getattr(args, 'step2_part', None)
        if case_id:
            log_name = 'hgtstart.case%d.log' % case_id
        elif step2_part:
            safe_part = re.sub(r'[^A-Za-z0-9_.-]+', '_', str(step2_part))
            log_name = 'hgtstart.step2_%s.log' % safe_part
        else:
            log_name = 'hgtstart.log'
        log_dir = os.path.join(args.workdir, 'logs')
        os.makedirs(log_dir, exist_ok=True)
        log_path = os.path.join(log_dir, log_name)
        _QUIET_LOG = open(log_path, 'a', buffering=1)
        sys.stdout = _QUIET_LOG
        sys.stderr.write('[quiet] progress log -> %s\n' % log_path)


@contextlib.contextmanager
def suppress_stdout_to_stderr():
    """Temporarily redirect stdout onto stderr, both at the Python level (print)
    and the fd level (subprocess), so that everything — including BUSCO output —
    lands on stderr (or the quiet log) while `hgtstart ... --case N > sh`
    captures only the case commands printed after this context exits.
    """
    saved_fd = os.dup(1)
    saved_stdout = sys.stdout
    sys.stdout.flush()
    destination = _QUIET_LOG if _QUIET_LOG is not None else sys.stderr
    os.dup2(destination.fileno(), 1)
    sys.stdout = destination
    try:
        yield
    finally:
        sys.stdout.flush()
        sys.stdout = saved_stdout
        os.dup2(saved_fd, 1)
        os.close(saved_fd)


def read_qid(qid):
    rows = []
    if not os.path.isfile(qid):
        return rows
    with open(qid) as f:
        for line in f:
            line = line.rstrip('\n')
            if not line or line.startswith('#'):
                continue
            fld = line.split('\t')
            if len(fld) >= 8:
                rows.append(fld)
    return rows


# ---------- argv normalization ----------
def normalize_argv(argv):
    """Accept -x and --x interchangeably: rewrite every -multi-char option to --.

    argparse treats '-case' as the short-option bundle '-c -a -s -e' and errors,
    so a single-dash multi-char flag can never match a '--' option. Normalizing
    '-case' -> '--case' up front makes both spellings identical, which is what
    callers want on the command line. Negative numbers ('-3', '-0.9') and bare
    values are left untouched.
    """
    out = []
    for a in argv:
        if a in ('-h', '--help') or a.startswith('--'):
            out.append(a)
        elif a.startswith('-') and len(a) > 1 and not a[1].isdigit():
            out.append('--' + a[1:])
        else:
            out.append(a)
    return out


# ---------- --case / --case-id split ----------
def split_cases(items, case_n, case_id):
    """Split `items` into `case_n` order-preserving balanced slices, return slice case_id (1..N).

    case_n=0 or case_id=0 -> return all items (no split).

    Balanced split: the first (n % case_n) slices carry one extra item, so every
    case gets floor(n/case_n) or ceil(n/case_n) items and no case is left empty.
    The legacy routinetree2.pl CASE() used fixed ceil-size sequential chunks,
    which left trailing cases with 0 items (e.g. 15039 items over 500 cases gave
    485x31 + 1x4 + 14x0) and unbalanced the run. The slice CONTENTS still tile the
    input exactly once in input order, so merged results are unchanged.
    """
    if not case_n or not case_id:
        return items
    if case_id < 1 or case_id > case_n:
        print('[ERR] --case-id %d out of range 1..%d' % (case_id, case_n), file=sys.stderr)
        sys.exit(2)
    n = len(items)
    base, extra = divmod(n, case_n)
    start = (case_id - 1) * base + min(case_id - 1, extra)
    size = base + (1 if case_id <= extra else 0)
    return items[start:start + size]


def _event_includes_step1(args):
    """True when this event chains step1 (buildhog) before step2/step3 in the
    SAME case worker (--step 123 / --step 12 / --step 1 / --step all). Then
    step2/step3 must shard by HOG group so they inherit THIS case's scandb
    (step1 only built its own slice). A standalone --step 2/--step 3 (step1
    already globally DONE, verified by the event-boundary gate) can shard by
    subgroup for balanced load, since the scandb is then read-only shared."""
    s = (getattr(args, 'step', 'all') or 'all')
    if s == 'all':
        return True
    toks = s.replace(',', ' ').split()
    expanded = []
    for t in toks:
        if t.isdigit() and len(t) > 1:
            expanded.extend(list(t))  # "123" -> ["1","2","3"]
        else:
            expanded.append(t)
    return '1' in expanded


def enforce_step1_separation(args):
    """Keep step1 and step2/3 in separate WORKERS under --case sharding.

    Combined generator requests are intercepted by case_pipeline before this
    gate. They emit a controller that creates separate worker events, each
    retaining the appropriate shard unit.

    step1 shards by HOG group (one scandb per group); a standalone step2/3 shards
    by subgroup for balanced load. Chaining step1+step2/3 in one case worker forces
    step2/3 to inherit the HOG-group shard (big HOG groups straggle). step2+step3
    MAY chain (--step 23). Returns an error string when the invocation is illegal,
    else None."""
    s = (getattr(args, 'step', 'all') or 'all')
    case = getattr(args, 'case', 0) or 0
    if not case:
        return None
    toks = s.replace(',', ' ').split()
    expanded = []
    for t in toks:
        if t.isdigit() and len(t) > 1:
            expanded.extend(list(t))  # "123" -> ["1","2","3"]
        else:
            expanded.append(t)
    has1 = '1' in expanded
    has23 = ('2' in expanded) or ('3' in expanded)
    if s == 'all' or (has1 and has23):
        return ('--step %s chains step1 with step2/3 in one worker, which is not allowed under '
                '--case %d sharding. step1 shards by HOG group (one scandb per group); '
                'step2/3 shard by subgroup for balanced load, so chaining them would '
                'force step2/3 to inherit the uneven HOG-group shard. Remove '
                '--case-id to generate the staged controller, or run step1 and '
                'step23 as separate worker events.' % (s, case))
    return None


# ---------- per-case progress tracking (fault tolerance) ----------
def progress_status_file(workdir, step, case_id):
    """Path of a worker status; non-sharded runs use 'all', outside case counts."""
    tag = 'case%d' % case_id if case_id else 'all'
    return os.path.join(workdir, '.progress', 'step%d' % step, tag)


def rerun_command(args, case_id):
    """Rebuild the full hgtstart command that reruns `case_id` (recorded on failure)."""
    import shlex
    argv = sys.argv[1:]
    base = []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a in ('--case', '--case-id'):
            i += 2
            continue
        if a.startswith('--case=') or a.startswith('--case-id='):
            i += 1
            continue
        base.append(a)
        i += 1
    mode = getattr(args, 'mode_tag', None) or 'multigenomes'
    cmd = [os.path.join(BASE_DIR, 'hgtstart'), '-mode', mode] + base \
        + ['--case', str(getattr(args, 'case', 0)), '--case-id', str(case_id)]
    return ' '.join(shlex.quote(c) for c in cmd)


def write_missing_commands(workdir, step, missing, commands=None, args=None):
    """缺案例清单 (用户点名 2026-11-17): 前一步未 DONE 的 case 全量清单 + 逐条
    可执行重跑命令。落盘到 .progress/stepN/missing_commands.sh (3 行头 + 每行一条
    命令, 与 case_commands 分片格式一致, 可直接批量重跑), 并向 stdout 打印编号清单。

    commands=None 时用 rerun_command(args, cid) 重建每个 case 的完整命令。
    四个 mode 共用: 分片案例重跑命令由 mode_tag/--case/argv 重建, 与谁调用无关。
    """
    folder = os.path.join(workdir, '.progress', 'step%d' % step)
    os.makedirs(folder, exist_ok=True)
    if commands is None:
        commands = [rerun_command(args, cid) for cid in missing]
    path = os.path.join(folder, 'missing_commands.sh')
    with open(path, 'w') as o:
        o.write('#!/bin/sh\n')
        o.write('# Missing cases for step%d (not DONE: no receipt / FAILED / RUNNING); '
                'run each line to rerun.\n' % step)
        o.write('set -e\n')
        for cmd in commands:
            o.write(cmd + '\n')
    print('[missing] step%d: %d case(s) not DONE; rerun commands -> %s'
          % (step, len(missing), path))
    for i, (cid, cmd) in enumerate(zip(missing, commands), 1):
        print('[missing] %3d. case %d: %s' % (i, cid, cmd))
    return path


def mark_case_start(workdir, step, case_id, command=''):
    """Record a case as RUNNING, with its rerun command."""
    f = progress_status_file(workdir, step, case_id)
    os.makedirs(os.path.dirname(f), exist_ok=True)
    with open(f, 'w') as o:
        o.write('RUNNING\n')
        if command:
            o.write('CMD\t%s\n' % command)


def mark_case_done(workdir, step, case_id):
    """Record a case as DONE; 最后一个案例完成后自动落盘 STEP_COMPLETE.json."""
    f = progress_status_file(workdir, step, case_id)
    os.makedirs(os.path.dirname(f), exist_ok=True)
    with open(f, 'w') as o:
        o.write('DONE\n')
    try:
        write_step_complete_summary(workdir, step)
    except OSError:
        pass  # 汇总落盘失败绝不影响案例 DONE 本身


def mark_case_failed(workdir, step, case_id, command='', err_tail=''):
    """Record a case as FAILED (keeps the rerun command + error tail)."""
    f = progress_status_file(workdir, step, case_id)
    os.makedirs(os.path.dirname(f), exist_ok=True)
    with open(f, 'w') as o:
        o.write('FAILED\n')
        if command:
            o.write('CMD\t%s\n' % command)
        if err_tail:
            o.write('ERR\t%s\n' % err_tail)


def read_case_status(workdir, step, case_id):
    """Return (status, command, err) for one case; status MISSING when never recorded."""
    f = progress_status_file(workdir, step, case_id)
    if not os.path.isfile(f):
        return ('MISSING', '', '')
    status, cmd, err = 'MISSING', '', ''
    with open(f) as o:
        for line in o:
            line = line.rstrip('\n')
            if line.startswith('CMD\t'):
                cmd = line[4:]
            elif line.startswith('ERR\t'):
                err = line[4:]
            elif line.strip():
                status = line.strip()
    return (status, cmd, err)


def check_step_complete(workdir, step, case_n):
    """Check that every case of `step` reached DONE.

    Returns (failed, incomplete): `failed` is [(case_id, cmd, err), ...] for cases
    that recorded FAILED; `incomplete` is [case_id, ...] for cases never recorded
    or still RUNNING (a case SIGKILLed mid-run stays RUNNING, so it lands here).
    """
    failed, incomplete = [], []
    for cid in range(1, case_n + 1):
        status, cmd, err = read_case_status(workdir, step, cid)
        if status == 'DONE':
            continue
        if status == 'FAILED':
            failed.append((cid, cmd, err))
        else:  # MISSING or RUNNING
            incomplete.append(cid)
    return failed, incomplete


def step_case_count(workdir, step):
    """Actual number of cases a step was sharded into, read from .progress/stepN/.

    The current --case may differ from the --case used for a PREVIOUS step
    (e.g. step1 sharded into 100 cases, step2 into 1000). scandb/trees live per
    HOG group (g*/), so shard granularity is free to vary across steps — a gate
    must therefore check the previous step's ACTUAL case count, never the current
    --case value. Returns 0 when the step was never run (no progress dir).
    """
    d = os.path.join(workdir, '.progress', 'step%d' % step)
    if not os.path.isdir(d):
        return 0
    return len([f for f in os.listdir(d) if re.fullmatch(r'case[1-9][0-9]*', f)])


def _step_total(workdir, step):
    """整步完成判定的 total: manifest 里该步分片 stage 的 case_n 优先
    (与 require_previous 同标准), 否则回退 .progress 实际 case 文件数。"""
    manifest_path = os.path.join(workdir, 'case_commands', 'manifest.json')
    try:
        if os.path.isfile(manifest_path):
            with open(manifest_path) as stream:
                manifest = json.load(stream)
            for group in manifest.get('stages', []):
                if str(step) in str(group.get('step', '')) and group.get('sharded'):
                    return int(manifest.get('case_n') or 0)
    except (OSError, ValueError):
        pass
    return step_case_count(workdir, step)


def step_complete_summary(workdir, step):
    """整步完成判定 (统一接口, 2026-11-17): 分片步全部 case 收据 DONE 才算完成;
    非分片 (step4/5 或单节点 'all' 标记) 看 all。返回 (done, total, missing)。"""
    folder = os.path.join(workdir, '.progress', 'step%d' % step)
    all_marker = os.path.join(folder, 'all')
    try:
        all_ok = os.path.isfile(all_marker) \
            and open(all_marker).read().splitlines()[:1] == ['DONE']
    except OSError:
        all_ok = False
    if all_ok:
        return 1, 1, []
    if step in (4, 5):
        # 非分片步: 未完成时恒为 0/1, missing=['all'] (与旧 check-step 语义一致)
        return 0, 1, ['all']
    total = _step_total(workdir, step)
    done = 0
    missing = []
    for cid in range(1, total + 1):
        f = os.path.join(folder, 'case%d' % cid)
        try:
            ok = os.path.isfile(f) and open(f).read().splitlines()[:1] == ['DONE']
        except OSError:
            ok = False
        if ok:
            done += 1
        else:
            missing.append(cid)
    return done, total, missing


def write_step_complete_summary(workdir, step):
    """最后一个案例完成后落盘 .progress/stepN/STEP_COMPLETE.json (用户可见的
    "整步完成"文件, 含时间戳); 未完成时不写。返回路径或 None。"""
    done, total, missing = step_complete_summary(workdir, step)
    if not total or missing:
        return None
    folder = os.path.join(workdir, '.progress', 'step%d' % step)
    path = os.path.join(folder, 'STEP_COMPLETE.json')
    payload = {'step': step, 'done': done, 'total': total, 'complete': True,
               'time': time.strftime('%Y-%m-%d %H:%M:%S')}
    tmp = path + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as o:
        json.dump(payload, o, sort_keys=True)
        o.write('\n')
    os.replace(tmp, path)
    print('[step%d] ALL %d/%d case(s) DONE -> %s' % (step, done, total, path))
    return path


def gate_previous_step(args, prev_step):
    """Event-boundary gate: check that every case of the PREVIOUS step is DONE.

    Called only at the START of an event (one `hgtstart --step XX` invocation),
    and only when `prev_step` is NOT part of the current --step combination
    (i.e. cross-event). Events run one after another, so the previous event is
    supposed to have finished already — this checks ONCE and exits on any
    missing/failed case. It must NEVER wait: a wait occupies a slot spinning
    while parallel sibling cases are starved of slots, which is exactly the
    deadlock the old step3 gate (wait for ALL step2 cases) created. Within one
    event, steps are chained in a single case worker and need no gate at all.
    """
    force = getattr(args, 'force', False)
    case_n = step_case_count(args.workdir, prev_step)
    if not case_n:
        cleanup_completed_steps(args, before_step=prev_step + 1)
        return  # previous step was never sharded (single-node or not run); nothing to gate
    failed, incomplete = check_step_complete(args.workdir, prev_step, case_n)
    if not failed and not incomplete:
        cleanup_completed_steps(args, before_step=prev_step + 1)
        return
    if force:
        print('[WARN] step%d incomplete (%d failed, %d unfinished); --force: proceeding'
              % (prev_step, len(failed), len(incomplete)), file=sys.stderr)
        cleanup_completed_steps(args, before_step=prev_step + 1)
        return
    for cid, cmd, err in failed:
        print('[ERR] step%d case %d FAILED%s'
              % (prev_step, cid, (': ' + err) if err else ''), file=sys.stderr)
    missing = sorted(set([cid for cid, _, _ in failed] + list(incomplete)))
    path = write_missing_commands(args.workdir, prev_step, missing, args=args)
    print('[ERR] step%d incomplete: %d/%d case(s) not DONE; full list + rerun '
          'commands in %s (or pass --force).' % (prev_step, len(missing), case_n, path),
          file=sys.stderr)
    sys.exit(2)


# ---- merge lock (heartbeat + stale reclaim) ----
# The merge lock is a mkdir (atomic across nodes on a shared FS). A holder that
# is SIGKILLed leaves the lock dir behind, which would otherwise stall every
# waiter for the full blind-wait budget. A daemon heartbeat thread touches the
# lock mtime while held; waiters reclaim the lock once the mtime goes stale.
_MERGE_LOCK_STALE = 600   # seconds without a heartbeat => holder is dead
_MERGE_LOCK_BEAT = 30     # heartbeat touch interval


def _try_acquire_merge_lock(lock):
    """Acquire the merge lock dir via atomic mkdir, reclaiming a stale lock.

    Returns True if THIS process now holds the lock (it must run the heartbeat
    and release it after merging); False if a fresh lock is held elsewhere (the
    caller should wait for the merge marker).
    """
    while True:
        try:
            os.mkdir(lock)
            os.utime(lock, None)
            return True
        except FileExistsError:
            try:
                age = time.time() - os.path.getmtime(lock)
            except OSError:
                age = 0.0
            if age > _MERGE_LOCK_STALE:
                shutil.rmtree(lock, ignore_errors=True)
                continue  # retry the mkdir
            return False


def _start_heartbeat(lock):
    """Start a daemon thread touching the lock mtime every _MERGE_LOCK_BEAT.

    Returns the stop event (set it before releasing the lock). If the process
    is SIGKILLed the thread dies with it and the mtime freezes — exactly how
    waiters detect the lock as stale.
    """
    stop = threading.Event()

    def _beat():
        while not stop.is_set():
            try:
                os.utime(lock, None)
            except OSError:
                pass
            stop.wait(_MERGE_LOCK_BEAT)

    t = threading.Thread(target=_beat, daemon=True)
    t.start()
    return stop


def _release_merge_lock(lock):
    """Drop the merge lock dir (heartbeat thread already stopped)."""
    if os.path.isdir(lock):
        shutil.rmtree(lock, ignore_errors=True)


def case_tracked(step):
    """Track worker completion and exclude cleanup while this step is running."""
    def deco(fn):
        def wrapper(args):
            case_id = getattr(args, 'case_id', 0) or 0
            tag = 'case%d' % case_id if case_id else 'all'
            cleanup_completed_steps(args, before_step=step)
            with storage_cleanup.step_lock(args.workdir, step):
                mark_case_start(args.workdir, step, case_id,
                                rerun_command(args, case_id) if case_id else '')
                if step in (1, 2, 3):
                    storage_cleanup.invalidate(args.workdir, step, tag)
                try:
                    result = fn(args)
                except BaseException:
                    import traceback
                    mark_case_failed(args.workdir, step, case_id,
                                     rerun_command(args, case_id) if case_id else '',
                                     traceback.format_exc()[-1500:])
                    raise
                mark_case_done(args.workdir, step, case_id)
            # Post-DONE per-case reclaim (-sss), outside the shared step lock so
            # the exclusive cleanup lock can be taken. Non-blocking: when sibling
            # cases still hold the step lock, the later case / step4 sweep covers
            # the leftovers (receipts already recorded by then).
            if case_id and getattr(args, 'savestoragespace', False):
                try:
                    if step == 2:
                        with storage_cleanup.step_lock(args.workdir, 2, exclusive=True) as acquired:
                            if acquired:
                                n = storage_cleanup.cleanup_step(
                                    args.workdir, 2,
                                    lambda tg: _cleanup_status(args.workdir, 2, tg))
                                if n:
                                    print('[step2] -sss: case %d reclaimed %d intermediate(s)'
                                          % (case_id, n))
                    elif step == 3:
                        _cleanup_step3_case(args, case_id)
                except Exception as exc:
                    print('[WARN] -sss: post-case cleanup failed (step%d case%d): %s'
                          % (step, case_id, exc), file=sys.stderr)
            cleanup_completed_steps(args, before_step=step + 1)
            return result
        return wrapper
    return deco


def read_groups_tsv(groups_tsv):
    """Read the global groups.tsv into [(rep, members, src_hog_gid), ...].

    Column 4 is the source HOG group dir that owns this subgroup's scandb; column 1
    is a global subgroup index and must never be used as a directory name (12040 HOG
    groups -> 15938 subgroups diverge). Returns (groups, legacy_tsv) where legacy_tsv
    means the file had no column 4.
    """
    groups = []
    legacy_tsv = False
    with open(groups_tsv) as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            fld = line.split('\t')
            if len(fld) >= 4 and fld[3].isdigit():
                src = int(fld[3])
            elif len(fld) >= 3:
                src = len(groups)
                legacy_tsv = True
            else:
                continue
            groups.append((fld[1], fld[2].split(','), src))
    return groups, legacy_tsv


def print_case_commands(mode, case_n):
    """Print N submission commands (--case-id 1..N) built from the current argv, then exit.

    Called when --case is set but --case-id is not: the user runs one command and
    gets N commands to submit on N nodes (one per node). Mirrors the original
    routinetree2.pl CASE() — print commands, let the user submit them separately.
    """
    import shlex
    base = []
    i = 0
    argv = normalize_argv(sys.argv[1:])
    while i < len(argv):
        a = argv[i]
        if a in ('--case', '--case-id'):
            i += 2
            continue
        if a.startswith('--case=') or a.startswith('--case-id='):
            i += 1
            continue
        base.append(a)
        i += 1
    hgtstart = os.path.join(BASE_DIR, 'hgtstart')
    # Submission commands are the result of this invocation, not progress logs.
    output = _COMMAND_STDOUT if _COMMAND_STDOUT is not None else sys.stdout
    print('## %s: task split into %d cases, submit each on one node:' % (mode, case_n),
          file=output)
    for x in range(1, case_n + 1):
        cmd = [hgtstart, '-mode', mode] + base + ['--case', str(case_n), '--case-id', str(x)]
        print(' '.join(shlex.quote(c) for c in cmd), file=output)
    print('# after all %d cases finish, run the next --step (it auto-merges this step).'
          % case_n, file=sys.stderr)
    sys.exit(0)


def write_qid(qid, rows):
    with open(qid, 'w') as f:
        for r in rows:
            f.write('\t'.join(r) + '\n')


def refresh_round1_qid_receipts(args):
    """step2 盖章 (stamp_qid_reps) 改写 Query_sequences_id.txt 后, 同步刷新
    逐案例 round1 receipt 的 query_annotations_sha256 + fingerprint.

    否则 step2/step3 拆开运行时, step3 新进程用磁盘文件的 sha256 比对
    receipt 里 step1 时代的旧哈希, 报 "Query identities changed since Step2"
    (2026-11-14 bug, 修复方案 A).
    """
    import json as _json
    import fcntl as _fcntl
    batch_root = os.path.join(args.workdir, '.round1_ex_batches')
    if not os.path.isdir(batch_root):
        return 0
    qid_sha = ex_step2._sha(args.qid_file)
    n = 0
    for receipt in sorted(os.path.join(batch_root, d, '.step2_inputs.json')
                          for d in os.listdir(batch_root)
                          if d.startswith('case')):
        if not os.path.isfile(receipt):
            continue
        try:
            lock_path = receipt + '.lock'
            with open(lock_path, 'a') as lock:
                _fcntl.flock(lock, _fcntl.LOCK_EX)
                with open(receipt) as f:
                    data = _json.load(f)
                data['query_annotations_sha256'] = qid_sha
                check_value = {k: v for k, v in data.items()
                               if k not in ('fingerprint', 'representatives', 'step1_sources')}
                data['fingerprint'] = hashlib.sha256(
                    _json.dumps(check_value, sort_keys=True).encode()).hexdigest()
                tmp = receipt + '.tmp.%d' % os.getpid()
                with open(tmp, 'w') as f:
                    _json.dump(data, f, indent=2, sort_keys=True)
                os.replace(tmp, receipt)
                _fcntl.flock(lock, _fcntl.LOCK_UN)
            n += 1
        except Exception as exc:
            print('[WARN] round1 receipt refresh failed %s: %s'
                  % (receipt, exc), file=sys.stderr)
    if n:
        print('[step2] refreshed %d round1 receipt(s) -> qid sha256 %s' % (n, qid_sha[:12]))
    return n


def record_step0_flank_n(args, targeted):
    """Record how many flank sequences step0 added for a target-mode run.

    Kept beside the shared workdir so later step3 invocations can detect a
    larger flank_n than the sequence pool/tree-building steps used.
    """
    path = os.path.join(args.workdir, '.hgtstart_step0.json')
    tmp = path + '.tmp.%d' % os.getpid()
    payload = {
        'version': 2,
        'flank_locus_policy': FLANK_LOCUS_POLICY,
        'flank_n': int(getattr(args, 'flank_n', 1)),
        'targeted': bool(targeted),
    }
    try:
        with open(tmp, 'w') as f:
            json.dump(payload, f, sort_keys=True)
            f.write('\n')
        os.replace(tmp, path)
    finally:
        try:
            os.remove(tmp)
        except FileNotFoundError:
            pass


def validate_step0_flank_n(args, target_mode=False):
    """Stop step3 if it requests more target flanks than step0 prepared."""
    path = os.path.join(args.workdir, '.hgtstart_step0.json')
    if not os.path.isfile(path):
        has_flanking_rows = False
        try:
            has_flanking_rows = any(len(row) > 9 and row[9] == 'FLANKING'
                                    for row in read_qid(args.qid_file))
        except (OSError, ValueError):
            pass
        if target_mode or has_flanking_rows:
            print('[WARN] step0 flank-n metadata is missing; cannot verify that '
                  'step0-2 prepared enough flank sequences. If step0 used a '
                  'smaller --flank-n than this step, rerun steps 0-2 in a clean '
                  'workdir first.',
                  file=sys.stderr)
        return

    try:
        with open(path) as f:
            meta = json.load(f)
        prepared = int(meta['flank_n'])
        was_targeted = bool(meta.get('targeted', False))
    except (OSError, ValueError, TypeError, KeyError):
        print('[WARN] could not read step0 flank-n metadata at %s; cannot verify '
              'the prepared flank sequences.' % path, file=sys.stderr)
        return

    # Full-proteome runs already contain all genes, so changing flank_n affects
    # only the step3 context filter and does not require rebuilding earlier steps.
    if not was_targeted:
        return

    requested = int(getattr(args, 'flank_n', 1))
    if requested > prepared:
        print('[ERR] --flank-n mismatch: step0 prepared %d flank gene(s) per side, '
              'but step3 requests %d. Rerun steps 0-2 with --flank-n %d '
              '(including all case workers) in a clean workdir, then rerun step3. '
              'Do not use --resume for the rebuild.'
              % (prepared, requested, requested), file=sys.stderr)
        sys.exit(2)


def resolve_names(val, single=False):
    """Resolve a parameter value into a list of names.

    Accepts a direct value ('GeneA'), a comma-separated list ('GeneA,GeneB'),
    or a file path (one name per line; '#' comments and blank lines skipped).

    When single=True the value must resolve to exactly one name (a file must
    name a single entry); more than one raises a clear error.
    """
    if not val:
        return []
    if os.path.isfile(val):
        names = []
        with open(val) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                names.append(line.split()[0])
    elif ',' in val:
        names = [x.strip() for x in val.split(',') if x.strip()]
    else:
        names = [val]
    if single and len(names) != 1:
        print('[ERR] %r must name exactly one entry, got %d (file must contain one name)'
              % (val, len(names)), file=sys.stderr)
        sys.exit(2)
    return names


def group_by_hog(rows):
    """Cross-genome HOG grouping. Entries whose HOG is NA each form their own group (keyed by nid to stay unique)."""
    groups = {}
    order = []
    for r in rows:
        hog = r[6] if r[6] not in ('NA', 'N/A', '') else '__nohog__:' + r[0]
        if hog not in groups:
            groups[hog] = []
            order.append(hog)
        groups[hog].append(r[0])
    return [(hog, groups[hog]) for hog in order]


def write_qid_col8(qid, nid2rep):
    """Write the mmseqs cluster representative into QID column 8 (NA where absent).

    Column 8 is mmseqs' slot: a non-NA value means mmseqs ran and assigned this gene
    to the cluster whose representative is that nid — the on-disk evidence of the
    grouping, exactly as Fan Laoshi specified (which --clust mode ran, whether mmseqs
    ran, and the group membership). Returns the number of genes written.
    """
    rows = read_qid(qid)
    changed = 0
    for r in rows:
        if len(r) >= 8 and r[0] in nid2rep:
            r[7] = nid2rep[r[0]]
            changed += 1
    write_qid(qid, rows)
    return changed


def write_qid_col9(qid, nid2grp):
    """Write the representative mark + group id into QID column 9 (NA elsewhere).

    Column 9 is the representative's own label: represent--<group id>. Only reps
    get a value (non-rep members stay NA), and only mmseqs modes call this
    (none/hog leave column 9 all-NA, since rep exists only where mmseqs ran).
    Returns the number of reps written.
    """
    rows = read_qid(qid)
    changed = 0
    for r in rows:
        while len(r) < 9:
            r.append('NA')
        if r[0] in nid2grp:
            r[8] = nid2grp[r[0]]
            changed += 1
    write_qid(qid, rows)
    return changed


def read_cluster_tsv(tsv):
    """mmseqs easy-cluster _cluster.tsv: each line is `rep \\t member`; aggregate by rep."""
    clusters = {}
    order = []
    with open(tsv) as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            fld = line.split('\t')
            if len(fld) < 2:
                continue
            rep, member = fld[0], fld[1]
            if rep not in clusters:
                clusters[rep] = []
                order.append(rep)
            clusters[rep].append(member)
    return [(rep, clusters[rep]) for rep in order]


def stamp_qid_reps(qid, groups, groups_dir, clust):
    """Stamp QID col8 (member -> rep nid) + col9 (rep -> represent--group id) from
    g<gid>/groups.tsv. Only mmseqs modes stamp; none/hog leave both columns NA.

    Idempotent: step0_group (single-node) calls it directly; merge_step1 calls it as
    a fallback after --case workers wrote their own g<gid>/groups.tsv. Both read the
    same authoritative groups.tsv (single-member groups and none/hog write groups.tsv
    but no mmseqs_map.tsv), so re-stamping is a no-op.
    """
    if clust not in ('hog+revolutionhtl', 'hog+mmseqs', 'mmseqs'):
        return
    nid2rep = {}
    nid2grp = {}
    for gid, (hog, members) in enumerate(groups):
        sub_tsv = os.path.join(groups_dir, 'g%d' % gid, 'groups.tsv')
        if not os.path.isfile(sub_tsv):
            continue
        if clust in ('hog+mmseqs', 'hog+revolutionhtl'):
            hog_arg = '__nohog__' if hog.startswith('__nohog__') else hog
            with open(sub_tsv) as f:
                for line in f:
                    fld = line.rstrip('\n').split('\t')
                    if len(fld) < 3:
                        continue
                    sidx, rep, ms = fld[0], fld[1], fld[2]
                    nid2grp[rep] = 'represent--%s--%s' % (hog_arg, sidx)
                    for m in ms.split(','):
                        nid2rep[m] = rep
        else:  # mmseqs global: group id = the cluster rep
            rep = hog[len('__nohog__:'):] if hog.startswith('__nohog__:') else members[0]
            nid2grp[rep] = 'represent--%s' % rep
            for m in members:
                nid2rep[m] = rep
    if nid2rep:
        write_qid_col8(qid, nid2rep)
    if nid2grp:
        write_qid_col9(qid, nid2grp)


def _read_clusters_file(path):
    """Read a persisted cluster file (rep \\t member1,member2,...), one cluster per line."""
    clusters = []
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            fld = line.split('\t')
            if len(fld) < 2:
                continue
            clusters.append((fld[0], fld[1].split(',')))
    return clusters


def _global_mmseqs(args):
    """Run mmseqs easy-cluster over ALL query sequences (--clust mmseqs), returning
    [(rep, [member,...]), ...]. The query pool is filesdir/all.faa (written by step0)."""
    fd = os.path.join(args.workdir, 'filesdir')
    groups_dir = os.path.join(args.workdir, 'groups')
    os.makedirs(groups_dir, exist_ok=True)
    all_faa = os.path.join(fd, 'all.faa')
    outprefix = os.path.join(groups_dir, 'global_mmseqs')
    tmp = os.path.join(groups_dir, '.gmmtmp')
    os.makedirs(tmp, exist_ok=True)
    mmseqs_bin = find_tool('mmseqs')
    thr = getattr(args, 'mmseqs_threshold', 0.9) or 0.9
    run([mmseqs_bin, 'easy-cluster', all_faa, outprefix, tmp,
         '--min-seq-id', str(thr), '-c', str(thr), '--cov-mode', '0',
         '--threads', str(args.th)])
    clusters = {}
    order = []
    with open(outprefix + '_cluster.tsv') as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            fld = line.split('\t')
            if len(fld) < 2:
                continue
            rep, member = fld[0], fld[1]
            if rep not in clusters:
                clusters[rep] = []
                order.append(rep)
            clusters[rep].append(member)
    return [(rep, clusters[rep]) for rep in order]


def group_by_clust(rows, args):
    """Group query rows according to --clust mode.

    Returns (groups, nid2rep_global) where groups is [(hog, [nid,...]), ...] (the same
    shape group_by_hog returns, so step1/merge_step1 stay uniform) and nid2rep_global
    is the mmseqs member->representative map — non-empty ONLY for --clust mmseqs, where
    mmseqs clusters globally in step1 (instead of inside each buildhog group).

    --clust mmseqs is expensive and must not be repeated by every --case worker, so the
    global clustering is persisted to groups/.mmseqs_clusters.tsv behind a mkdir lock
    (same pattern as merge_step1): the first worker clusters, the rest wait and read.
    """
    if hasattr(args, 'family_group'):
        return [args.family_group], {}
    clust = (getattr(args, 'clust', 'hog+mmseqs') or 'hog+mmseqs').lower()

    if clust == 'none':
        return [(r[6] if r[6] not in ('NA', 'N/A', '') else '__nohog__:' + r[0], [r[0]])
                for r in rows], {}

    if clust == 'hog':
        return group_by_hog(rows), {}

    if clust == 'mmseqs':
        groups_dir = os.path.join(args.workdir, 'groups')
        os.makedirs(groups_dir, exist_ok=True)
        clu_file = os.path.join(groups_dir, '.mmseqs_clusters.tsv')
        lock = os.path.join(groups_dir, '.mmseqs_clusters.lock')
        if os.path.isfile(clu_file) and os.path.getsize(clu_file) > 0:
            clusters = _read_clusters_file(clu_file)
        else:
            try:
                os.mkdir(lock)
            except FileExistsError:
                deadline = time.time() + 86400
                while time.time() < deadline:
                    if os.path.isfile(clu_file) and os.path.getsize(clu_file) > 0:
                        break
                    time.sleep(5)
                else:
                    print('[ERR] mmseqs: timed out waiting for another worker\'s global cluster',
                          file=sys.stderr)
                    sys.exit(2)
                clusters = _read_clusters_file(clu_file)
            else:
                try:
                    clusters = _global_mmseqs(args)
                    with open(clu_file, 'w') as o:
                        for rep, members in clusters:
                            o.write('%s\t%s\n' % (rep, ','.join(members)))
                finally:
                    shutil.rmtree(lock, ignore_errors=True)
        groups = [('__nohog__:' + rep, members) for rep, members in clusters]
        nid2rep = {}
        for rep, members in clusters:
            for m in members:
                nid2rep[m] = rep
        return groups, nid2rep

    # default hog+mmseqs: HOG grouping, mmseqs subdivides inside each buildhog group
    return group_by_hog(rows), {}


def write_members_fasta(fd, members, out):
    """Read member sequences from filesdir and write them as a merged fasta (header forced to nid)."""
    n = 0
    with open(out, 'w') as o:
        for nid in members:
            p = os.path.join(fd, nid)
            if not os.path.isfile(p):
                continue
            seq = ''
            with open(p) as f:
                for line in f:
                    if line.startswith('>'):
                        continue
                    seq += line.strip()
            if not seq:
                continue
            o.write('>%s\n%s\n' % (nid, seq))
            n += 1
    return n


# ---------- taxonomy (replicates hgtstart2, for 3-term defn generation) ----------
_CHROMALVEOLATE = {
    '33630': ('Chromalveolate', 'Alveolata'),
    '543769': ('Chromalveolate', 'Rhizaria'),
    '33634': ('Chromalveolate', 'Stramenopiles'),
    '3027': ('Chromalveolate', 'Cryptophyta'),
    '2830': ('Chromalveolate', 'Haptophyta'),
}
_BASAL_EUK_KINGDOM = {
    '38254': ('Glaucophyta', 'Glaucophyta'),       # Glaucocystophyceae (e.g. Cyanophora paradoxa 2762)
    '3027285': ('Glaucophyta', 'Glaucophyta'),     # Glaucophyta phylum/clade
    '554915': ('Amoebozoa', None),                 # Amoebozoa
    '2611352': ('Excavata', None),                 # Discoba
    '2611341': ('Excavata', None),                 # Metamonada
    '172820': ('Apusozoa', None),                  # Apusozoa
}
_MODERN_KINGDOM_TO_DOMAIN = {
    'Methanobacteriati': 'Archaea',
    'Thermoproteati': 'Archaea',
    'Promethearchaeati': 'Archaea',
    'Nanobdellati': 'Archaea',
    'Bacillati': 'Bacteria',
    'Pseudomonadati': 'Bacteria',
    'Thermotogati': 'Bacteria',
    'Fusobacteriati': 'Bacteria',
    'Abadenavirae': 'Viruses',
    'Bamfordvirae': 'Viruses',
    'Helvetiavirae': 'Viruses',
    'Heunggongvirae': 'Viruses',
    'Loebvirae': 'Viruses',
    'Orthornavirae': 'Viruses',
    'Pararnavirae': 'Viruses',
    'Sangervirae': 'Viruses',
    'Shotokuvirae': 'Viruses',
    'Trapavirae': 'Viruses',
    'Zilligvirae': 'Viruses',
    'Monodnaviria': 'Viruses',
    'Riboviria': 'Viruses',
    'Varidnaviria': 'Viruses',
    'Duplodnaviria': 'Viruses',
    'Adnaviria': 'Viruses',
    'Ribozyviria': 'Viruses',
}


def load_taxonomy(taxdir):
    parent, rank, names = {}, {}, {}
    nodes = os.path.join(taxdir, 'nodes.dmp')
    namesf = os.path.join(taxdir, 'names.dmp')
    merged = os.path.join(taxdir, 'merged.dmp')
    if os.path.isfile(nodes):
        with open(nodes) as f:
            for line in f:
                m = re.match(r'(\d+)\s*\|\s*(\d+)\s*\|\s*([^|]+)\s*\|', line)
                if m:
                    tid, pid, r = m.group(1), m.group(2), m.group(3).strip()
                    if tid != pid:
                        parent[tid] = pid
                        rank[tid] = r
    if os.path.isfile(namesf):
        with open(namesf) as f:
            for line in f:
                m = re.match(r'(\d+)\s*\|\s*([^|]+)\s*\|[^|]*\|\s*scientific name', line)
                if m:
                    names[m.group(1)] = m.group(2).strip()
    if os.path.isfile(merged):
        with open(merged) as f:
            for line in f:
                m = re.match(r'(\d+)\s*\|\s*(\d+)\s*\|', line)
                if m:
                    parent[m.group(1)] = m.group(2)
    return parent, rank, names


def lineage_3term(taxid, parent, rank, names):
    species = genus = phylum = kingdom = superkingdom = 'NA'
    cur = str(taxid)
    loop = 0
    springid = None
    while loop < 100:
        if cur in _CHROMALVEOLATE:
            kingdom, phylum = _CHROMALVEOLATE[cur]
            break
        if cur in _BASAL_EUK_KINGDOM:
            k_override, p_override = _BASAL_EUK_KINGDOM[cur]
            kingdom = k_override
            if p_override and phylum == 'NA':
                phylum = p_override
            break
        name = names.get(cur, '')
        name = name.replace('.', '')
        rankn = rank.get(cur, '')
        if name == 'Opisthokonta':
            kingdom = 'Opisthokonta.' + (names.get(springid, '') if springid else '')
            break
        if rankn == 'species':
            species = name.replace(' ', '_')
        elif rankn == 'genus':
            genus = name
        elif rankn == 'phylum':
            phylum = name
        elif rankn == 'kingdom':
            kingdom = name
        elif rankn in ('superkingdom', 'domain'):
            superkingdom = name
            break
        springid = cur
        p = parent.get(cur)
        if not p or p == cur:
            break
        cur = p
        loop += 1
    if kingdom in _MODERN_KINGDOM_TO_DOMAIN:
        kingdom = _MODERN_KINGDOM_TO_DOMAIN[kingdom]
    if superkingdom in _MODERN_KINGDOM_TO_DOMAIN:
        superkingdom = _MODERN_KINGDOM_TO_DOMAIN[superkingdom]
    if superkingdom in ('Bacteria', 'Archaea', 'Viruses'):
        kingdom = superkingdom
    if kingdom == 'NA' and superkingdom != 'NA':
        kingdom = superkingdom
    if phylum == 'Rhodophyta':
        kingdom = phylum
    elif phylum in ('Glaucophyta', 'Glaucocystophyceae'):
        kingdom = 'Glaucophyta'
        phylum = 'Glaucophyta'
    if species == 'NA':
        species = genus
    return '%s--%s--%s' % (kingdom, phylum, species)


def query_3term_defn(taxid, orig_id, taxdump):
    """Generate the query's 3-term defn: lineage.orig_id@@taxid. Fall back to hid@@taxid when no taxdump is available."""
    if taxdump and os.path.isdir(taxdump):
        parent, rank, names = load_taxonomy(taxdump)
        lin = lineage_3term(taxid, parent, rank, names)
        return '%s.%s@@%s' % (lin, orig_id, taxid)
    return '%s@@%s' % (orig_id, taxid)


def merge_step1(args, strict=False):
    """Assemble global groups.tsv + Database_sequences_id.txt from g*/ files.

    Idempotent (marker file) + atomic (mkdir lock) so multiple --case-id workers
    calling it concurrently merge exactly once. strict=True (case mode) requires
    every group's groups.tsv (completeness); strict=False (single-node step1)
    falls back to treating a group with no groups.tsv as one whole group.
    """
    groups_dir = os.path.join(args.workdir, 'groups')
    global_tsv = os.path.join(groups_dir, 'groups.tsv')
    marker = os.path.join(args.workdir, '.merged.step1')
    if os.path.isfile(marker):
        args.groups_tsv = global_tsv
        args.scandb_dir = groups_dir
        return

    lock = os.path.join(args.workdir, '.merge.step1.lock')
    if not _try_acquire_merge_lock(lock):
        # Another case worker holds a fresh merge lock; wait for its marker. The
        # lock holder may itself be waiting for all step1 groups.tsv (strict wait),
        # which can take as long as the slowest step1 case — so mirror that 24h
        # budget. (A stale lock is reclaimed inside _try_acquire_merge_lock.)
        deadline = time.time() + 86400
        while time.time() < deadline:
            if os.path.isfile(marker):
                args.groups_tsv = global_tsv
                args.scandb_dir = groups_dir
                return
            time.sleep(5)
        print('[ERR] merge step1: timed out waiting for another case', file=sys.stderr)
        sys.exit(2)

    stop = _start_heartbeat(lock)
    try:
        rows = read_qid(args.qid_file)
        clust = (getattr(args, 'clust', 'hog+mmseqs') or 'hog+mmseqs').lower()
        groups, _ = group_by_clust(rows, args)
        n = len(groups)
        missing = [gid for gid in range(n)
                   if not os.path.isfile(os.path.join(groups_dir, 'g%d' % gid, 'groups.tsv'))]
        if strict:
            # Fault-tolerance gate (case mode): report every step1 case that failed
            # or never finished BEFORE merging. A single dead case must not silently
            # block the whole pipeline (the old behaviour was a 24h blind wait on
            # groups.tsv). --force skips the gate and merges whatever finished.
            force = getattr(args, 'force', False)
            # Gate checks step1's ACTUAL case count (read from .progress/step1/),
            # not the current --case: step1 may have been sharded into 100 cases
            # while step2 runs with --case 1000 (scandb/trees are per HOG group,
            # so shard granularity is free to vary across steps).
            case_n = step_case_count(args.workdir, 1)
            failed = incomplete = []
            if case_n:
                failed, incomplete = check_step_complete(args.workdir, 1, case_n)
            problems = bool(failed or incomplete or missing)
            if problems and not force:
                for cid, cmd, err in failed:
                    print('[ERR] step1 case %d FAILED%s'
                          % (cid, (': ' + err) if err else ''), file=sys.stderr)
                    if cmd:
                        print('[ERR]   rerun: %s' % cmd, file=sys.stderr)
                if incomplete:
                    print('[ERR] step1 case(s) not finished: %s'
                          % ','.join(map(str, incomplete)), file=sys.stderr)
                if missing:
                    print('[ERR] step1: %d/%d groups missing groups.tsv'
                          % (len(missing), n), file=sys.stderr)
                print('[ERR] step1 incomplete; merge blocked. '
                      'Rerun the listed cases, or pass --force.', file=sys.stderr)
                sys.exit(2)
            if problems and force:
                print('[WARN] step1 incomplete (%d failed, %d unfinished, %d groups missing groups.tsv); '
                      '--force: merging finished cases only'
                      % (len(failed), len(incomplete), len(missing)), file=sys.stderr)
        gidx = 0
        with open(global_tsv, 'w') as o:
            for gid, (hog, members) in enumerate(groups):
                sub_tsv = os.path.join(groups_dir, 'g%d' % gid, 'groups.tsv')
                if os.path.isfile(sub_tsv):
                    with open(sub_tsv) as f:
                        for line in f:
                            line = line.rstrip('\n')
                            if not line:
                                continue
                            fld = line.split('\t')
                            if len(fld) >= 3:
                                # col4 = source HOG group dir (g<gid>) that owns this
                                # subgroup's scandb. Column 1 is a GLOBAL subgroup index
                                # and must never be used as a directory name: mmseqs
                                # subdivides HOG groups, so 12040 groups yield 15938
                                # subgroups and the two numbering spaces diverge.
                                o.write('%d\t%s\t%s\t%d\n' % (gidx, fld[1], fld[2], gid))
                                gidx += 1
                else:
                    o.write('%d\t%s\t%s\t%d\n' % (gidx, members[0], ','.join(members), gid))
                    gidx += 1
        merged_dbseq = os.path.join(args.workdir, 'Database_sequences_id.txt')
        if n == 1:
            sub_dbseq = os.path.join(groups_dir, 'g0', 'Database_sequences_id.txt')
            if os.path.lexists(merged_dbseq):
                os.unlink(merged_dbseq)
            dbseq_count = 0
            if os.path.isfile(sub_dbseq):
                try:
                    os.link(os.path.realpath(sub_dbseq), merged_dbseq)
                except OSError:
                    shutil.copy2(sub_dbseq, merged_dbseq)
                with open(merged_dbseq, 'rb') as f:
                    for chunk in iter(lambda: f.read(1 << 20), b''):
                        dbseq_count += chunk.count(b'\n')
            else:
                open(merged_dbseq, 'w').close()
            print('[merge] step1 -> %s (%d rows, %d dbseq)' % (global_tsv, gidx, dbseq_count))
        else:
            seen = set()
            with open(merged_dbseq, 'w') as o:
                for gid in range(n):
                    sub_dbseq = os.path.join(groups_dir, 'g%d' % gid, 'Database_sequences_id.txt')
                    if not os.path.isfile(sub_dbseq):
                        continue
                    with open(sub_dbseq) as f:
                        for line in f:
                            line = line.rstrip('\n')
                            if not line:
                                continue
                            nid = line.split('\t')[0]
                            if nid in seen:
                                continue
                            seen.add(nid)
                            o.write(line + '\n')
            print('[merge] step1 -> %s (%d rows, %d dbseq)' % (global_tsv, gidx, len(seen)))

        # Stamp QID col8 (member -> rep nid) + col9 (rep -> represent--group id) —
        # idempotent fallback. step0_group stamps directly when single-node; under
        # --case the workers skip stamping, so merge reconstructs BOTH from
        # g<gid>/groups.tsv (authoritative: single-member groups and none/hog write
        # groups.tsv but no mmseqs_map.tsv).
        stamp_qid_reps(args.qid_file, groups, groups_dir, clust)
        refresh_round1_qid_receipts(args)
        open(marker, 'w').close()
    finally:
        stop.set()
        _release_merge_lock(lock)
    args.groups_tsv = global_tsv
    args.scandb_dir = groups_dir


# ---------- step 1 ----------
def read_hog_map(hog_tsv):
    """Parse annotate output: {nid: HOG}. Header row is skipped."""
    hog_map = {}
    with open(hog_tsv) as f:
        header = None
        for line in f:
            fld = line.rstrip('\n').split('\t')
            if header is None:
                header = fld
                continue
            if len(fld) >= 2:
                hog_map[fld[0]] = fld[1]
    return hog_map


def _step0_annotate_oma(args):
    """step0 annotate (global): OMAmer batch annotation over ALL sequences -> hog.tsv,
    then fill the HOG column of Query_sequences_id.txt.

    The serial entry batches all sequences to load the H5 once. The distributed
    multigenomes entry annotates independent batches against that same H5. Case workers
    (step1/2/3) only READ the shared all.faa / hog.tsv produced here.
    """
    fd = os.path.join(args.workdir, 'filesdir')
    hog_tsv = os.path.join(args.workdir, 'hog.tsv')
    clust = (getattr(args, 'clust', 'hog+mmseqs') or 'hog+mmseqs').lower()
    # resume: skip when hog.tsv already exists. --clust mmseqs never writes hog.tsv
    # (OMAmer is skipped below), so its resume path must not early-return here.
    if (clust != 'mmseqs' and getattr(args, 'resume', False)
            and os.path.isfile(hog_tsv) and os.path.getsize(hog_tsv) > 0):
        print('[step0] SKIP annotate: %s already exists' % hog_tsv)
        return
    rows = read_qid(args.qid_file)
    if not rows:
        print('[ERR] annotate needs split first: %s empty/absent (run --step 0)' % args.qid_file,
              file=sys.stderr)
        sys.exit(2)
    nids = [r[0] for r in rows]

    merged = os.path.join(fd, 'all.faa')
    with open(merged, 'w') as o:
        for nid in nids:
            p = os.path.join(fd, nid)
            if not os.path.isfile(p):
                continue
            seq = ''
            with open(p) as f:
                for line in f:
                    if line.startswith('>'):
                        continue
                    seq += line.strip()
            o.write('>%s\n%s\n' % (nid, seq))

    # --clust mmseqs: grouping is a global mmseqs easy-cluster (group_by_clust) and
    # buildhog passes -hog '__nohog__' (its hogidx lookup is a no-op), so OMAmer HOG
    # annotation is unused downstream. all.faa above is still written (the global
    # mmseqs cluster + step1 hmmscan read it); QID col7 (HOG) stays 'NA'.
    if clust == 'mmseqs':
        print('[step0] SKIP annotate (OMAmer): --clust mmseqs groups by mmseqs, HOG unused')
        return

    omamer_db = args.omamer_db or os.path.join(
        args.db, 'routinedatabase', 'oma', 'omamerdb.h5')
    if os.path.isfile(omamer_db):
        # annotate is single-process (omamer ~14GB/process), so its concurrency budget
        # is th x pj (same total as the multi-process steps); annotate clamps to
        # omamer's own -t bound internally (Mac 32 / HPC 24).
        _pj = getattr(args, 'pj', 1) or 1
        run([block('annotate'), '-i', merged, '-d', omamer_db,
             '-o', hog_tsv, '-t', str(args.th * _pj)])
        hog_map = read_hog_map(hog_tsv)
        if not hog_map:
            print('[ERR] annotate produced no HOGs (hog.tsv empty): %s. '
                  'omamer search failed or returned no output, so downstream steps '
                  'would run with empty HOGs. Aborting.' % hog_tsv, file=sys.stderr)
            sys.exit(2)
        for r in rows:
            if r[0] in hog_map:
                r[6] = hog_map[r[0]]
        write_qid(args.qid_file, rows)
        print('[step0] annotate: %d HOGs filled' % len(hog_map))
    else:
        print('[step0] SKIP annotate: omamerdb.h5 not found at %s' % omamer_db)


def step0_annotate(args):
    # Native OMA HOG annotation remains in step0. EX searches wait until
    # step2, when subgroup representatives and step1 scandbs are available.
    _step0_annotate_oma(args)


def cluster_family(args, gfa, gdir):
    outprefix = os.path.join(gdir, 'clust')
    tmp = os.path.join(gdir, '.mmtmp')
    os.makedirs(tmp, exist_ok=True)
    mmseqs_bin = find_tool('mmseqs')
    thr = getattr(args, 'mmseqs_threshold', 0.9) or 0.9
    run([mmseqs_bin, 'easy-cluster', gfa, outprefix, tmp,
         '--min-seq-id', str(thr), '-c', str(thr), '--cov-mode', '0',
         '--threads', str(args.th), '-v', '0'])
    return read_cluster_tsv(outprefix + '_cluster.tsv')


@case_tracked(0)
def step0_group(args):
    """step0 grouping (global): cross-genome grouping by --clust + in-group mmseqs
    subdivision + representative selection.

    Groups the annotated rows (--clust none|hog|mmseqs|hog+mmseqs), writes each
    group's query FASTA (groups/g<gid>.fa), runs in-group mmseqs subdivision for
    hog+mmseqs, and writes the subgroups to g<gid>/groups.tsv + g<gid>/mmseqs_map.tsv.
    QID column 8 (cluster rep nid) and column 9 (represent--<group id>) are stamped
    here; buildhog (step1) then only hmmscans + builds the scandb from these reps.

    The mmseqs subdivision is case-shardable: --case N --case-id X runs only this
    case's HOG groups (split/annotate/coregene are skipped by the caller when
    --case-id is set, since they are global). step1+ re-derive the same groups
    from QID (idempotent).
    """
    fd = os.path.join(args.workdir, 'filesdir')
    rows = read_qid(args.qid_file)
    if not rows:
        print('[ERR] step0 group needs split+annotate first: %s empty/absent (run --step 0)'
              % args.qid_file, file=sys.stderr)
        sys.exit(2)

    clust = (getattr(args, 'clust', 'hog+mmseqs') or 'hog+mmseqs').lower()
    groups, _ = group_by_clust(rows, args)
    print('[step0] --clust %s: %d groups from %d genes' % (clust, len(groups), len(rows)))

    groups_dir = os.path.join(args.workdir, 'groups')
    os.makedirs(groups_dir, exist_ok=True)
    pj = getattr(args, 'pj', 1) or 1
    do_mmseqs = (clust == 'hog+mmseqs')
    case_n = getattr(args, 'case', 0) or 0
    case_id = getattr(args, 'case_id', 0) or 0
    my_gids = split_cases(list(range(len(groups))), case_n, case_id)
    if case_id:
        print('[step0] case %d/%d: %d of %d HOG groups' % (case_id, case_n, len(my_gids), len(groups)))

    def run_one(gid):
        hog, members = groups[gid]
        gdir = os.path.join(groups_dir, 'g%d' % gid)
        os.makedirs(gdir, exist_ok=True)
        gfa = os.path.join(groups_dir, 'g%d.fa' % gid)
        if not os.path.isfile(gfa):
            write_members_fasta(fd, members, gfa)
        if getattr(args, 'resume', False) and os.path.isfile(os.path.join(gdir, 'groups.tsv')):
            return gid  # resume: subgroup already computed
        if clust == 'hog+revolutionhtl':
            parts = args.orthology_subgroups
            if not parts or sorted(n for part in parts for n in part) != sorted(members):
                raise ValueError('Prepared query orthology does not cover the family')
            with open(os.path.join(gdir, 'groups.tsv'), 'w') as output:
                for idx, part in enumerate(parts):
                    output.write('%d\t%s\t%s\n' % (idx, part[0], ','.join(part)))
        elif do_mmseqs and len(members) > 1:
            # Similarity clustering for representative selection.
            groups_out = cluster_family(args, gfa, gdir)
            with open(os.path.join(gdir, 'mmseqs_map.tsv'), 'w') as o:
                for rep, ms in groups_out:
                    for m in ms:
                        o.write('%s\t%s\n' % (m, rep))
            with open(os.path.join(gdir, 'groups.tsv'), 'w') as o:
                for i, (rep, ms) in enumerate(groups_out):
                    o.write('%d\t%s\t%s\n' % (i, rep, ','.join(ms)))
        else:
            # whole group = one subgroup (none/hog/mmseqs, or single-member group)
            if hog.startswith('__nohog__:'):
                rep = hog[len('__nohog__:'):]  # mmseqs global: rep = the cluster rep
            else:
                rep = members[0]
            with open(os.path.join(gdir, 'groups.tsv'), 'w') as o:
                o.write('0\t%s\t%s\n' % (rep, ','.join(members)))
        return gid

    if pj <= 1:
        for gid in my_gids:
            run_one(gid)
    else:
        with ThreadPoolExecutor(max_workers=pj) as ex:
            list(ex.map(run_one, my_gids))

    # Stamp QID col8 (member -> rep nid) + col9 (rep -> represent--group id).
    # Only single-node (no --case) stamps here: a case worker only knows its own
    # slice of groups, so under --case it leaves the stamping to merge_step1.
    if not case_id:
        stamp_qid_reps(args.qid_file, groups, groups_dir, clust)

    # NOTE: do NOT merge_step1 here — the global Database_sequences_id.txt is
    # assembled from g<gid>/Database_sequences_id.txt, which buildhog (step1)
    # writes. step1's merge_step1 (or step2's strict merge) builds it after the
    # scandbs exist.
    print('[step0] grouping + mmseqs done (%d groups)' % len(groups))


def _cleanup_status(workdir, step, tag):
    case_id = int(tag[4:]) if tag.startswith('case') else 0
    return read_case_status(workdir, step, case_id)[0]


def _cleanup_step3_case(args, case_id):
    """-sss: reclaim this DONE step3 case's regenerable intermediates.

    Deletes only the per-case blastdir/alignmentdir — they are deterministic
    transforms of the retained filesdir top-10 evidence and are regenerated on a
    -cutoff re-run. Keeps the re-run minimal set: .caseN/ fragments, treedir.caseN
    trees + *.info.txt/*.candidates.txt, filesdir/, receipts, groups.tsv, ID files.
    Receipts are recorded BEFORE deletion (storage_cleanup target/proof machinery).
    """
    if not getattr(args, 'savestoragespace', False) or not case_id:
        return
    # Durable downstream proof: the retained per-case fragment. Deleting the
    # regenerable blast/alignment dirs is only authorized while it still exists.
    fragment = os.path.join(args.workdir, '.case%d' % case_id, 'HGT_final_info.txt')
    if not os.path.isfile(fragment):
        return
    outputs = [storage_cleanup.proof(args.workdir, fragment)]
    entries = []
    for rel in ('.case%d/blastdir' % case_id, '.case%d/alignmentdir' % case_id,
                'blastdir.case%d' % case_id, 'alignmentdir.case%d' % case_id):
        path = os.path.join(args.workdir, rel)
        if os.path.isdir(path) and not os.path.islink(path):
            try:
                entries.append(storage_cleanup.target(args.workdir, path, outputs))
            except OSError as exc:
                print('[WARN] -sss: step3 case %d target %s skipped: %s'
                      % (case_id, rel, exc), file=sys.stderr)
    if not entries:
        return
    storage_cleanup.record(args.workdir, 3, 'case%d' % case_id, entries)
    with storage_cleanup.step_lock(args.workdir, 3, exclusive=True) as acquired:
        if acquired:
            removed = storage_cleanup.cleanup_step(
                args.workdir, 3, lambda tag: _cleanup_status(args.workdir, 3, tag))
            if removed:
                print('[step3] -sss: case %d reclaimed %d intermediate dir(s)'
                      % (case_id, removed))


def _active_engine(args):
    """本运行实际使用的搜索引擎 (diamond|blastp|mmseqs|None=未知)。

    None (如 -sst auto 且无法就地判定) 时 -sss 保守处理: 不登记任何引擎家族,
    两套桶库都保留。
    """
    sst = str(getattr(args, 'sst', None) or 'mmseqs').lower()
    if sst in ('diamond', 'blastp', 'mmseqs'):
        return sst
    return None


def _record_step1_cleanup(args, batch_tblout, scan_faa, case_id, gids):
    """Retain exact disposable paths and proof of every completed group output."""
    tag = 'case%d' % case_id if case_id else 'all'
    outputs = []
    ex_dir = os.path.realpath(ex_families.search_dir(args.db))
    for gid in gids:
        group_dir = os.path.join(args.workdir, 'groups', 'g%d' % gid)
        subdb_dir = os.path.join(group_dir, 'subdb')
        if os.path.islink(subdb_dir) and os.path.realpath(subdb_dir) == ex_dir:
            # A fallback points to the shared input database, not an output we
            # own. Prove the local group and placeholder without weakening the
            # cleanup guard against paths outside this run.
            outputs.extend([os.path.join(group_dir, 'groups.tsv'),
                            os.path.join(group_dir, 'search_db.faa')])
        else:
            outputs.append(os.path.join(subdb_dir, 'subdb_list.txt'))
    if not case_id:
        outputs.append(args.groups_tsv)
    outputs += [path for path in (batch_tblout, batch_tblout + '.sig') if os.path.isfile(path)]
    try:
        proofs = [storage_cleanup.proof(args.workdir, path) for path in outputs]
        paths = [batch_tblout + '.log'] + ([scan_faa] if case_id else [])
        entries = [storage_cleanup.target(args.workdir, path, proofs)
                   for path in paths if os.path.isfile(path)]
        # -sss 增益计划·第三步: mmseqs 聚类中间物 (step0 --clust hog+mmseqs 写入,
        # step1 建 scandb 时已消费完毕, groups.tsv 保留) 与"非活动引擎"的 mmseqs
        # 桶库家族 (active != mmseqs 时才登记, 活动家族必须保留)。
        active = _active_engine(args)
        for gid in gids:
            group_dir = os.path.join(args.workdir, 'groups', 'g%d' % gid)
            # 5b: search_db.faa 的引擎索引族 (孤儿索引) — 先登记索引族再谈本体
            # (本体保留: step2 的 -db 输入 + 两引擎 makedb 重建源, 见保留表)。
            if os.path.isdir(group_dir):
                for name in sorted(os.listdir(group_dir)):
                    if not name.startswith('search_db.faa.'):
                        continue
                    path = os.path.join(group_dir, name)
                    if not os.path.isfile(path):
                        continue
                    try:
                        entries.append(storage_cleanup.target(args.workdir, path, proofs))
                    except OSError as exc:
                        print('[WARN] -sss: step1 search_db family %s skipped: %s'
                              % (name, exc), file=sys.stderr)
            for rel in ('.mmtmp', 'clust_all_seqs.fasta', 'clust_cluster.tsv',
                        'clust_rep_seq.fasta', 'mmseqs_map.tsv'):
                path = os.path.join(group_dir, rel)
                if (rel == '.mmtmp' and os.path.isdir(path) and not os.path.islink(path)) \
                        or (rel != '.mmtmp' and os.path.isfile(path)):
                    try:
                        entries.append(storage_cleanup.target(args.workdir, path, proofs))
                    except OSError as exc:
                        print('[WARN] -sss: step1 mmseqs target %s skipped: %s'
                              % (rel, exc), file=sys.stderr)
            if active and active != 'mmseqs':
                subdb_dir = os.path.join(group_dir, 'subdb')
                if os.path.isdir(subdb_dir) and not os.path.islink(subdb_dir):
                    for name in sorted(os.listdir(subdb_dir)):
                        if '.mmseqs' not in name:
                            continue
                        path = os.path.join(subdb_dir, name)
                        if not os.path.isfile(path):
                            continue
                        try:
                            entries.append(storage_cleanup.target(args.workdir, path, proofs))
                        except OSError as exc:
                            print('[WARN] -sss: step1 mmseqs family %s skipped: %s'
                                  % (name, exc), file=sys.stderr)
        storage_cleanup.record(args.workdir, 1, tag, entries)
    except OSError as exc:
        print('[WARN] step1 cleanup receipt unavailable; retaining unproven files: %s' % exc,
              file=sys.stderr)


def _adopt_legacy_step1_cleanup(args):
    """Recover old successful workers only when their scan signature proves ownership."""
    folder = os.path.join(args.workdir, 'groups')
    if not os.path.isdir(folder):
        return
    for name in os.listdir(folder):
        match = re.fullmatch(r'hmmscan_(all|case[1-9][0-9]*)\.tblout\.sig', name)
        if not match:
            continue
        tag = match.group(1)
        if os.path.isfile(storage_cleanup.receipt_path(args.workdir, 1, tag)):
            continue
        status = _cleanup_status(args.workdir, 1, tag)
        legacy_all = tag == 'all' and status == 'MISSING' and os.path.isfile(
            os.path.join(args.workdir, '.merged.step1'))
        if status != 'DONE' and not legacy_all:
            continue
        scan = os.path.join(folder, 'hmmscan_%s.faa' % tag) if tag != 'all' else os.path.join(
            args.workdir, 'filesdir', 'all.faa')
        try:
            with open(os.path.join(folder, name)) as stream:
                signature = stream.read().strip().split('\t')
            with open(scan) as stream:
                ids = [line[1:].split()[0] for line in stream if line.startswith('>')]
            wanted = set(ids)
            groups = []
            for group_name in os.listdir(folder):
                group_match = re.fullmatch(r'g([0-9]+)\.fa', group_name)
                if not group_match:
                    continue
                with open(os.path.join(folder, group_name)) as stream:
                    members = [line[1:].split()[0] for line in stream if line.startswith('>')]
                if members and set(members).issubset(wanted):
                    groups.append((int(group_match.group(1)), members))
            h = hashlib.md5()
            for gid, members in sorted(groups):
                h.update(('g%d\n' % gid).encode())
                for nid in members:
                    h.update((nid + '\n').encode())
            if signature != [str(len(groups)), str(len(ids)), h.hexdigest()]:
                continue
            if set(nid for _, members in groups for nid in members) != wanted:
                continue
            if any(not os.path.isfile(os.path.join(folder, 'g%d' % gid, 'subdb', 'subdb_list.txt'))
                   for gid, _ in groups):
                continue
            if legacy_all:
                mark_case_done(args.workdir, 1, 0)
            _record_step1_cleanup(args, os.path.join(folder, 'hmmscan_%s.tblout' % tag),
                                  scan, int(tag[4:]) if tag != 'all' else 0,
                                  [gid for gid, _ in groups])
        except (OSError, ValueError, IndexError):
            continue


def cleanup_completed_steps(args, before_step=6):
    """Apply -sss to eligible earlier workers, including outputs archived by step4."""
    if not getattr(args, 'savestoragespace', False):
        return
    for step in (1, 2, 3):
        if step >= before_step:
            continue
        with storage_cleanup.step_lock(args.workdir, step, exclusive=True) as acquired:
            if not acquired:
                continue
            if step == 1:
                _adopt_legacy_step1_cleanup(args)
            elif step == 2:
                _adopt_legacy_step2_cleanup(args)
            removed = storage_cleanup.cleanup_step(
                args.workdir, step, lambda tag: _cleanup_status(args.workdir, step, tag))
            if removed:
                print('[step%d] -sss: removed %d completed intermediate(s)' % (step, removed))


def _cleanup_step1_hmmscan(args, batch_tblout, scan_faa, case_id):
    """Remove only this completed worker's regenerable scan inputs/report.

    Keep the batch tblout and its signature for --resume.  In a non-sharded
    run scan_faa is filesdir/all.faa, which is a shared pipeline input and must
    never be deleted here.  Call only after every buildhog has succeeded (and,
    for a non-sharded run, after the global merge has also succeeded).
    """
    if not getattr(args, 'savestoragespace', False):
        return
    paths = [batch_tblout + '.log']
    if case_id:
        paths.append(scan_faa)
    for path in paths:
        try:
            os.remove(path)
        except FileNotFoundError:
            pass
        except OSError as exc:
            print('[WARN] step1 completed, but could not remove temporary file %s: %s'
                  % (path, exc), file=sys.stderr)


def build_source_group(args, groups, groups_dir, gid, batch_ok):
    hog, members = groups[gid]
    gdir = os.path.join(groups_dir, 'g%d' % gid)
    os.makedirs(gdir, exist_ok=True)
    # resume: skip groups whose buildhog already built the scandb
    if getattr(args, 'resume', False) and os.path.isfile(os.path.join(gdir, 'subdb', 'subdb_list.txt')):
        return gid, gdir, members
    hog_arg = '__nohog__' if hog.startswith('__nohog__') else hog
    cmd = [block('buildhog'),
           '-q', os.path.join(groups_dir, 'g%d.fa' % gid),
           '-hog', hog_arg,
           '-db', args.db, '-o', gdir, '-th', str(args.th),
           '-sst', str(getattr(args, 'sst', None) or 'mmseqs')]
    if batch_ok:
        cmd.append('--skip-hmmscan')
    if getattr(args, 'skip_vogscan', False):
        cmd.append('--skip-vogscan')
    if getattr(args, 'domain_representatives', False):
        cmd.append('--domain-representatives')
    if getattr(args, 'pfam_db', None):
        cmd += ['--pfam-db', args.pfam_db]
    if getattr(args, 'pool_cache_dir', None):
        cmd += ['--reuse-pool-cache', str(args.pool_cache_dir)]
    if getattr(args, 'force', False):
        cmd.append('--force')
    run(cmd)
    return gid, gdir, members

@case_tracked(1)
def step1_buildhog(args):
    """step1 = buildhog (per group, case-shardable). Annotate is step0 (global)."""
    _guard_finalized(args)
    fd = os.path.join(args.workdir, 'filesdir')
    rows = read_qid(args.qid_file)
    if not rows:
        print('[ERR] step1 needs step0 split+annotate first: %s empty/absent (run --step 0)' % args.qid_file,
              file=sys.stderr)
        sys.exit(2)

    # Cross-genome grouping by --clust (none|hog|mmseqs|hog+mmseqs) — already
    # computed in step0 (step0_group); re-derive the SAME groups idempotently from
    # QID to shard this case. mmseqs subdivision + QID col8/col9 stamping already
    # happened in step0, so step1 only hmmscans + builds the scandb.
    clust = (getattr(args, 'clust', 'hog+mmseqs') or 'hog+mmseqs').lower()
    groups, _ = group_by_clust(rows, args)
    print('[step1] --clust %s: %d groups from %d genes' % (clust, len(groups), len(rows)))

    # 1c. hmmscan is SHARDED PER CASE: one hmmscan over only this case's groups'
    #     sequences (Pfam.hmm ~1.3GB -> ~1.3-2GB RSS, loaded once per case), then
    #     the tblout is split per group and buildhog runs --skip-hmmscan in
    #     parallel (-pj). Memory per process is what decides global vs sharded:
    #     hmmscan at 1.3-2GB fits 48-64 cases on one node (62-128GB of 376-502GB),
    #     so sharding it is what puts the whole cluster to work; only annotate
    #     (OMAmer, ~14GB/process) is forced to stay global in step0.
    groups_dir = os.path.join(args.workdir, 'groups')
    os.makedirs(groups_dir, exist_ok=True)
    pj = getattr(args, 'pj', 1) or 1
    case_n = getattr(args, 'case', 0) or 0
    case_id = getattr(args, 'case_id', 0) or 0
    all_gids = list(range(len(groups)))
    my_gids = split_cases(all_gids, case_n, case_id)  # case_n=0/case_id=0 → all
    if case_id:
        print('[step1] case %d/%d: %d of %d HOG groups' % (case_id, case_n, len(my_gids), len(groups)))

    # hmmscan for THIS case only: with --case, concatenate this case's group fastas
    # into one query (hmmscan_caseN.faa); without --case the whole all.faa IS this
    # case. One hmmscan per case (Pfam.hmm loaded once per case, ~1.3-2GB RSS), then
    # the tblout is split back into per-group g*/hmmscan.tblout so buildhog can run
    # with --skip-hmmscan.
    pfam_hmm = getattr(args, 'pfam_db', '') or os.path.join(
        args.db, 'routinedatabase', 'pfam', 'Pfam.hmm')
    tag = ('case%d' % case_id) if case_id else 'all'
    all_faa = os.path.join(fd, 'all.faa')
    batch_tblout = os.path.join(groups_dir, 'hmmscan_%s.tblout' % tag)
    sig_file = batch_tblout + '.sig'
    nid_to_gid = {}
    sig_h = hashlib.md5()
    for gid in my_gids:
        sig_h.update(('g%d\n' % gid).encode())
        for nid in groups[gid][1]:
            nid_to_gid[nid] = gid
            sig_h.update((nid + '\n').encode())

    if case_id:
        # only this case's groups' sequences (the atomic unit is the HOG group)
        scan_faa = os.path.join(groups_dir, 'hmmscan_case%d.faa' % case_id)
        nseq = 0
        with open(scan_faa, 'w') as o:
            for gid in my_gids:
                gfa = os.path.join(groups_dir, 'g%d.fa' % gid)
                if not os.path.isfile(gfa):
                    continue
                with open(gfa) as f:
                    for line in f:
                        if line.startswith('>'):
                            nseq += 1
                        o.write(line)
    else:
        # no sharding: all.faa (written by step0 annotate) already IS every group
        scan_faa = all_faa
        nseq = len(nid_to_gid)
    sig = '%d\t%d\t%s' % (len(my_gids), nseq, sig_h.hexdigest())

    batch_ok = False
    if not os.path.isfile(pfam_hmm):
        print('[step1] WARN: Pfam.hmm not found (%s); buildhog will hmmscan per group (slow)'
              % pfam_hmm, file=sys.stderr)
    elif not (os.path.isfile(scan_faa) and nseq):
        print('[step1] WARN: no query sequences for %s (%s); skipping batch hmmscan'
              % (tag, scan_faa), file=sys.stderr)
    else:
        prev_sig = ''
        if os.path.isfile(sig_file):
            with open(sig_file) as f:
                prev_sig = f.read().strip()
        if getattr(args, 'resume', False) and prev_sig == sig and os.path.isfile(batch_tblout) and os.path.getsize(batch_tblout) > 0:
            print('[step1] hmmscan(%s): reuse existing %s' % (tag, batch_tblout))
        else:
            hmmscan_bin = find_tool('hmmscan')
            # hmmscan runs ALONE (buildhog hasn't started), so it gets the full
            # concurrency budget = -th (per-tool threads) x -pj (process parallelism).
            # Same total as the buildhog phase (pj processes x th threads each), so
            # step1 keeps one CPU level throughout instead of dropping to pj threads.
            run([hmmscan_bin, '--cpu', str(args.th * pj), '--tblout', batch_tblout,
                 '-o', batch_tblout + '.log', pfam_hmm, scan_faa])
            with open(sig_file, 'w') as f:
                f.write(sig + '\n')
        batch_ok = True

    if batch_ok:
        gid_lines = {}
        with open(batch_tblout) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                fld = line.split()
                if len(fld) >= 3:
                    g = nid_to_gid.get(fld[2])
                    if g is not None:
                        gid_lines.setdefault(g, []).append(line)
        for gid in my_gids:
            gdir = os.path.join(groups_dir, 'g%d' % gid)
            os.makedirs(gdir, exist_ok=True)
            with open(os.path.join(gdir, 'hmmscan.tblout'), 'w') as o:
                o.writelines(gid_lines.get(gid, []))
        print('[step1] hmmscan(%s): %d seqs scanned (Pfam.hmm loaded once), tblout split -> %d groups'
              % (tag, nseq, len(my_gids)))

    def run_one(gid):
        return build_source_group(args, groups, groups_dir, gid, batch_ok)

    if pj <= 1:
        for gid in my_gids:
            run_one(gid)
    else:
        with ThreadPoolExecutor(max_workers=pj) as ex:
            futs = [ex.submit(run_one, gid) for gid in my_gids]
            for f in futs:
                f.result()  # propagate exceptions

    # With --case, each case leaves its own g*/groups.tsv and skips the global
    # aggregate; the merge step (next --step) assembles the global groups.tsv.
    if case_id:
        if not my_gids:
            # 空案例 (-case 大于实际候选蛋白数): 视为合法完成, 明确写 DONE 收据,
            # 否则 step23 的 require_previous 会因缺失标记永久卡死 (2026-11-13 bug).
            print('[step1] case %d/%d: no groups assigned (empty case) -> DONE'
                  % (case_id, case_n))
            mark_case_done(args.workdir, 1, case_id)
            _cleanup_step1_hmmscan(args, batch_tblout, scan_faa, case_id)
            return
        _record_step1_cleanup(args, batch_tblout, scan_faa, case_id, my_gids)
        _cleanup_step1_hmmscan(args, batch_tblout, scan_faa, case_id)
        print('[step1] case %d/%d buildhog done (%d groups); global merge left to next step'
              % (case_id, case_n, len(my_gids)))
    # 每 HOG 组: 三管线搜索 + 10x Pick → 序列池 → 组统一库 makedb → 立即删该组 scandb
    if str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes') \
            and getattr(args, 'seqsearchtool', args.sst):
        try:
            from importlib.machinery import SourceFileLoader
            r1_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   'lib', 'round1_pool.py')
            r1 = SourceFileLoader('round1_pool', r1_path).load_module()
            round1_out = os.path.join(args.workdir, '.round1')
            built = r1.prepare(args, groups, my_gids, round1_out)
            print('[step1] round1 pools: %d group(s) built' % len(built))
        except Exception as exc:
            raise RuntimeError('Round1 pools failed; stop before publishing a successful step1') from exc
        return

    if case_id:
        return  # All sharded buildhog workers must finish before the global merge.

    # Aggregate the global groups.tsv (group → representative → members, across all HOG groups)
    merge_step1(args, strict=False)
    _record_step1_cleanup(args, batch_tblout, scan_faa, case_id, my_gids)
    _cleanup_step1_hmmscan(args, batch_tblout, scan_faa, case_id)
    print('[step1] buildhog done -> %s' % args.groups_tsv)



def _round2_input(group_dir, source_gid, representative):
    """Require one evidenced Round1 outcome; never fall back to ordinary search."""
    directory = os.path.join(group_dir, 'round2')
    database = os.path.join(directory, 'round2.faa.dmnd')
    fasta = os.path.join(directory, 'round2.faa')
    receipt = os.path.join(directory, 'round2.empty.json')
    gates = os.path.join(directory, 'early-gates.json')
    if os.path.isfile(gates):
        with open(gates) as stream:
            gate = json.load(stream).get(representative)
        if gate and gate.get('decision') == 'reject':
            if gate['query'] != representative:
                raise ValueError('First-round gate identity mismatch')
            return dict(mode='rejected', gate=gate)
    if os.path.isfile(database):
        if os.path.exists(receipt):
            raise ValueError('Conflicting empty receipt and round2 index: ' + directory)
        if not os.path.isfile(fasta) or os.path.getsize(fasta) == 0:
            raise ValueError('Round2 index lacks nonempty FASTA: ' + directory)
        return {'mode': 'database', 'database': database}
    if not os.path.isfile(receipt):
        raise FileNotFoundError('Missing round2 index or validated empty receipt: ' + directory)
    with open(receipt, 'rb') as stream:
        raw = stream.read()
    evidence = json.loads(raw)
    if (evidence.get('status') != 'all_queries_succeeded_no_selected_sequences'
            or type(evidence.get('gid')) is not int or evidence['gid'] != source_gid
            or type(evidence.get('selected_ids')) is not int or evidence['selected_ids'] != 0
            or type(evidence.get('sequence_count')) is not int or evidence['sequence_count'] != 0
            or not isinstance(evidence.get('queries'), list)
            or not evidence['queries'] or len(set(evidence['queries'])) != len(evidence['queries'])
            or representative not in evidence['queries']):
        raise ValueError('Invalid Round1 empty pool identity/outcome: ' + receipt)
    with open(fasta, 'rb') as stream:
        pool = stream.read()
    digest = hashlib.sha256(pool).hexdigest()
    if pool or digest != evidence.get('round2_faa_sha256'):
        raise ValueError('Empty pool FASTA/checksum mismatch: ' + fasta)
    return {'mode': 'empty', 'receipt': receipt,
            'receipt_sha256': hashlib.sha256(raw).hexdigest(), 'pool_sha256': digest,
            'source_gid': source_gid, 'representative': representative}


def _emit_empty_round2(outdir, representative, evidence):
    """Publish an evidenced empty combined result, without launching a search."""
    if evidence.get('mode') != 'empty' or evidence.get('representative') != representative:
        raise ValueError('Empty round2 publication identity mismatch')
    os.makedirs(outdir, exist_ok=True)
    member_artifacts.publish(os.path.join(outdir, representative + '_2refseq_merged'), '')
    ex_step2._publish(os.path.join(outdir, '.round2_empty_result.json'),
                     dict(evidence, status='no_selected_sequences', search_executed=False))


def _collect_subgroup_artifacts(args, gid, rep, members, is_flank, outdir, names):
    """Publish member-labelled copies of representative evidence, with provenance."""
    fd = os.path.join(args.workdir, 'filesdir')
    td = os.path.join(args.workdir, 'treedir')
    # A Step1 fallback scandb can be the EX database itself. _buildtree_cmd
    # intentionally omits a duplicate -exdb search in that case; its evidence
    # is already in _2refseq_hmm, including a valid zero-hit (empty) file.
    ex_in_main = False
    ex_source = os.path.join(outdir, rep + '_2refseq_ex')
    if not os.path.isfile(ex_source) and getattr(args, 'db', None):
        group_file = getattr(args, 'groups_tsv', os.path.join(args.workdir, 'groups', 'groups.tsv'))
        if os.path.isfile(group_file):
            groups, _ = read_groups_tsv(group_file)
            if gid < len(groups) and groups[gid][0] == rep:
                source_gid = groups[gid][2]
                subdb = os.path.join(args.workdir, 'groups', 'g%d' % source_gid, 'subdb')
                exdb = ex_families.search_dir(args.db)
                ex_in_main = (os.path.isfile(os.path.join(subdb, 'subdb_list.txt'))
                              and ex_step2.same_target(subdb, exdb))
    suffixes = ('_2refseq_hmm',) if ex_in_main else ('_2refseq_ex', '_2refseq_hmm')
    # Round2 has one combined search, not separate MAIN and EX evidence.
    # Require its actual native artifact when the source group has a round2 DB.
    round2_merged = False
    if is_flank or str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes'):
        group_file = getattr(args, 'groups_tsv', os.path.join(args.workdir, 'groups', 'groups.tsv'))
        if os.path.isfile(group_file):
            groups, _ = read_groups_tsv(group_file)
            if gid < len(groups) and groups[gid][0] == rep:
                source_gid = groups[gid][2]
                _round2_input(os.path.join(args.workdir, 'groups', 'g%d' % source_gid),
                              source_gid, rep)
                suffixes = ('_2refseq_merged',)
                round2_merged = True
                ex_in_main = False
    sources = [(os.path.join(outdir, rep + suffix), fd, suffix) for suffix in suffixes]
    tree_available = False
    if not is_flank:
        rep_tree = os.path.join(outdir, rep + '.treefile')
        if not os.path.isfile(rep_tree):
            candidates = sorted(os.path.join(outdir, f) for f in os.listdir(outdir)
                                if f.endswith('.treefile'))
            if len(candidates) > 1:
                raise RuntimeError('Ambiguous trees for representative ' + rep)
            rep_tree = candidates[0] if candidates else None
        tree_available = bool(rep_tree and os.path.isfile(rep_tree))
        if tree_available:
            sources += [(rep_tree, td, '.treefile'),
                        (os.path.join(outdir, rep + '.phy.txt'), fd, '.phy.txt')]
    tips = getattr(args, 'tree_queries', {}).get(rep, [rep])
    anchors = getattr(args, 'tree_source', {})
    joint_status = {}
    if tree_available and len(tips) > 1:
        with open(os.path.join(outdir, 'joint-status.json')) as stream:
            joint_status = json.load(stream)
        joint_dir = os.path.join(args.workdir, 'joint_trees')
        os.makedirs(joint_dir, exist_ok=True)
        shutil.copyfile(rep_tree, os.path.join(joint_dir, rep + '.nwk'))
        shutil.copyfile(os.path.join(outdir, 'joint-status.json'), os.path.join(joint_dir, rep + '.status.json'))
    outputs = []
    for source, parent, suffix in sources:
        if not os.path.isfile(source):
            if suffix == '.phy.txt':
                continue
            raise FileNotFoundError(source)
        for member in members:
            name = names.get(member, member) if suffix == '.treefile' else member
            destination = os.path.join(parent, name + suffix)
            origin, anchor = source, rep
            if len(tips) > 1 and suffix in ('.treefile', '.phy.txt'):
                if member not in tips and not joint_status['projection_allowed']:
                    continue
                anchor = anchors[member]
                extension = '.nwk' if suffix == '.treefile' else suffix
                origin = os.path.join(outdir, 'focal-' + anchor + extension)
                if not os.path.isfile(origin):
                    continue  # This query did not survive trimming.
            text = member_artifacts.content(origin, anchor, member, names)
            member_artifacts.publish(destination, text)
            outputs.append({'source': os.path.basename(origin), 'source_query': anchor, 'member': member,
                            'path': os.path.relpath(destination, args.workdir),
                            'sha256': member_artifacts.sha(text)})
    record = {'schema': 1, 'gid': gid, 'representative': rep,
              'search_only': is_flank, 'tree_available': tree_available,
              'ex_search_in_main_fallback': ex_in_main,
              'search_evidence_mode': 'round2_merged' if round2_merged else 'main_ex',
              'evidence': 'subgroup representative; member labels projected, not independent searches or trees',
              'outputs': outputs}
    if len(tips) > 1:
        record.update(joint_status=joint_status, tree_queries=tips, tree_source={n: anchors[n] for n in members},
                      evidence='One external search; joint tree with real query tips; focal views pruned from the joint tree.')
    # Keep the provenance outside bt_* so -sss cleanup cannot remove it.
    provenance = os.path.join(fd, 'member_projections', 'g%d.json' % gid)
    os.makedirs(os.path.dirname(provenance), exist_ok=True)
    ex_step2._publish(provenance, record)
    record['provenance_path'] = os.path.relpath(provenance, args.workdir)
    record['provenance_sha256'] = storage_cleanup.digest(provenance)
    ex_step2._publish(os.path.join(outdir, 'member_projection.json'), record)
    return is_flank or tree_available


def _step2_cleanup_entry(args, gid, rep, members, is_flank, outdir=None, defn_map=None,
                         recover_alignment=False, committed_mapping=()):
    """Prove that each final buildtree artifact has a durable downstream copy."""
    outdir = outdir or os.path.join(args.workdir, 'bt_%d' % gid)
    if not os.path.isdir(outdir) or os.path.islink(outdir):
        return None
    if defn_map is None:
        defn_map = {row[0]: row[1] for row in read_qid(args.qid_file)}
    projected = os.path.join(outdir, 'member_projection.json')
    if os.path.isfile(projected):
        try:
            with open(projected) as stream:
                record = json.load(stream)
            if record['schema'] != 1 or record['representative'] != rep or record['gid'] != gid:
                return None
            if not is_flank and not record.get('tree_available'):
                return None
            proofs = []
            for item in record['outputs']:
                if os.path.basename(item['source']) != item['source'] or item['member'] not in members:
                    return None
                text = member_artifacts.content(os.path.join(outdir, item['source']),
                                                item.get('source_query', rep), item['member'], defn_map)
                proof = {'path': item['path'], 'sha256': member_artifacts.sha(text)}
                if proof['sha256'] != item['sha256'] or not storage_cleanup.output_available(args.workdir, proof):
                    return None
                proofs.append(proof)
            provenance = {'path': record['provenance_path'], 'sha256': record['provenance_sha256']}
            if not proofs or not storage_cleanup.output_available(args.workdir, provenance):
                return None
            proofs.append(provenance)
            mapping = []
            s2l = os.path.join(outdir, 'short2long.tsv')
            if os.path.isfile(s2l):
                with open(s2l) as stream:
                    mapping = [line.rstrip('\n').split('\t')[:2] for line in stream if '\t' in line]
            entry = storage_cleanup.target(args.workdir, outdir, proofs, mapping)
            entry['path'] = 'bt_%d' % gid
            return entry
        except (OSError, ValueError, KeyError, TypeError):
            return None
    copies = []
    alignment_copies = []
    suffixes = ('_2refseq_merged',) if os.path.isfile(os.path.join(outdir, rep + '_2refseq_merged')) else ('_2refseq_hmm', '_2refseq_ex')
    for suffix in suffixes:
        src = os.path.join(outdir, rep + suffix)
        if os.path.isfile(src):
            copies.append((src, os.path.join(args.workdir, 'filesdir', rep + suffix)))
    if is_flank:
        if not copies:
            return None
    else:
        tree = os.path.join(outdir, rep + '.treefile')
        if not os.path.isfile(tree):
            choices = sorted(os.path.join(outdir, name) for name in os.listdir(outdir)
                             if name.endswith('.treefile'))
            tree = choices[0] if choices else None
        if not tree or not os.path.isfile(os.path.join(outdir, 'short2long.tsv')):
            return None
        _cid = getattr(args, 'case_id', 0) or 0
        copy_dir = os.path.join(args.workdir, 'treedir', 'case%d' % _cid) if _cid \
            else os.path.join(args.workdir, 'treedir')
        os.makedirs(copy_dir, exist_ok=True)
        for member in members:
            copies.append((tree, os.path.join(copy_dir,
                                               defn_map.get(member, member) + '.treefile')))
        alignment = os.path.join(outdir, rep + '.phy.txt')
        if os.path.isfile(alignment):
            alignment_copies = [(alignment, os.path.join(args.workdir, 'filesdir', member + '.phy.txt'))
                                for member in members]
            copies.extend(alignment_copies)
    proofs = []
    try:
        missing_alignments = []
        for source, destination in copies:
            item = {'path': os.path.relpath(destination, args.workdir),
                    'sha256': storage_cleanup.digest(source)}
            if not storage_cleanup.output_available(args.workdir, item):
                if (recover_alignment and (source, destination) in alignment_copies
                        and not os.path.lexists(destination)):
                    # Before this version, the final alignment lived only in bt_*.
                    # Prove the source is an ordinary pipeline file; copy it only
                    # after every other durable output and the ID map is verified.
                    storage_cleanup.proof(args.workdir, source)
                    missing_alignments.append((source, destination, item))
                else:
                    return None
            proofs.append(item)
        mapping = []
        s2l = os.path.join(outdir, 'short2long.tsv')
        if os.path.isfile(s2l):
            with open(s2l) as stream:
                for line in stream:
                    fields = line.rstrip('\n').split('\t')
                    if len(fields) >= 2:
                        mapping.append(fields[:2])
        if missing_alignments:
            if not all(tuple(pair) in committed_mapping for pair in mapping):
                return None
            filesdir = os.path.join(args.workdir, 'filesdir')
            # Check the destination parent without following a symbolic link.
            storage_cleanup.target(args.workdir, filesdir, [])
            if any(os.path.dirname(destination) != filesdir
                   for _, destination, _ in missing_alignments):
                return None
            for source, destination, item in missing_alignments:
                fd, temporary = tempfile.mkstemp(prefix='.legacy-alignment-', dir=filesdir)
                try:
                    with os.fdopen(fd, 'wb') as output, open(source, 'rb') as input_stream:
                        shutil.copyfileobj(input_stream, output)
                    if storage_cleanup.digest(temporary) != item['sha256']:
                        raise OSError('Legacy alignment changed during recovery: %s' % source)
                    # Publish a complete file atomically, without replacing an
                    # existing alignment. The bytes and sequence IDs stay intact.
                    os.link(temporary, destination)
                finally:
                    os.remove(temporary)
        entry = storage_cleanup.target(args.workdir, outdir, proofs, mapping)
        # Both the live and archived directory share this canonical target name.
        entry['path'] = 'bt_%d' % gid
        return entry
    except OSError:
        return None


def _adopt_legacy_step2_cleanup(args):
    """Recover old completed runs only if all recorded workers finished successfully."""
    receipt_dir = os.path.join(args.workdir, '.cleanup', 'step2')
    if os.path.isdir(receipt_dir) and any(name.endswith('.json') for name in os.listdir(receipt_dir)):
        return
    progress = os.path.join(args.workdir, '.progress', 'step2')
    tags = [name for name in os.listdir(progress)
            if re.fullmatch(r'all|case[1-9][0-9]*', name)] if os.path.isdir(progress) else []
    if tags and any(_cleanup_status(args.workdir, 2, tag) != 'DONE' for tag in tags):
        return
    if not tags:
        # Older unsharded runs had no status. Require a downstream completion
        # artifact and no recorded buildtree failure before verifying every copy.
        if not any(os.path.isfile(os.path.join(args.workdir, name))
                   for name in ('.merged.step3', 'HGT_final_info.txt')):
            return
        if os.path.isfile(os.path.join(args.workdir, 'treedir', '.step2_failed', 'all')):
            return
    try:
        groups, _ = read_groups_tsv(args.groups_tsv)
        rows = read_qid(args.qid_file)
        gene_types = {row[0]: row[9] if len(row) > 9 else 'TARGET' for row in rows}
        defn_map = {row[0]: row[1] for row in rows}
        committed_mapping = set()
        idmap = os.path.join(args.workdir, 'Database_sequences_id.txt')
        if os.path.isfile(idmap):
            with open(idmap) as stream:
                for line in stream:
                    fields = line.rstrip('\n').split('\t')
                    if len(fields) >= 2:
                        committed_mapping.add(tuple(fields[:2]))
        owners = {}
        for tag in tags or ['all']:
            if tag == 'all':
                owners[tag] = range(len(groups))
                continue
            # A legacy case marker records its actual subgroup count. Summing
            # preceding case counts recovers its slice without assuming that
            # the current invocation uses the previous run's --case value.
            case_id = int(tag[4:])
            offset = 0
            count = None
            for cid in range(1, case_id + 1):
                marker = os.path.join(args.workdir, 'treedir', '.step2_done', 'case%d' % cid)
                try:
                    with open(marker) as stream:
                        match = re.fullmatch(r'([0-9]+) groups\s*', stream.read())
                    if match is None:
                        break
                    count = int(match.group(1))
                except OSError:
                    break
                if cid == case_id and offset + count <= len(groups):
                    owners[tag] = range(offset, offset + count)
                offset += count
        for tag, gids in owners.items():
            entries = []
            for gid in gids:
                rep, members, _ = groups[gid]
                for parent in (args.workdir, os.path.join(args.workdir, '_run')):
                    entry = _step2_cleanup_entry(args, gid, rep, members,
                                                 gene_types.get(rep) == 'FLANKING',
                                                 os.path.join(parent, 'bt_%d' % gid), defn_map,
                                                 recover_alignment=True,
                                                 committed_mapping=committed_mapping)
                    if entry:
                        entries.append(entry)
            if entries:
                if not tags:
                    mark_case_done(args.workdir, 2, 0)
                storage_cleanup.record(args.workdir, 2, tag, entries)
    except (OSError, AttributeError):
        return


def homolog_sampling_args(args):
    flags = ['-py', str(getattr(args, 'py', 100)), '-cs', str(getattr(args, 'cs', 50)),
             '-sf', str(getattr(args, 'sf', 10))]
    if getattr(args, 'tt', None) is not None:
        flags.extend(['-tt', str(args.tt)])
    return flags


def _buildtree_cmd(args, rep_fa, scandb, subdb_dir, has_subdb, outdir,
                   th=None, is_flank=False, round2_db=''):
    """Build the buildtree command line (shared by the probe pass and run_one,
    so the two never drift apart)."""
    bt_cmd = [block('buildtree'), '-q', rep_fa, '-db', scandb,
              '-o', outdir, '-th', str(th if th is not None else getattr(args, 'th', 1)),
              '-sst', 'mmseqs' if is_flank else str(getattr(args, 'sst', None) or 'mmseqs'),
              '-align', args.align, '-tbt', args.tbt]
    bt_cmd += homolog_sampling_args(args)
    if getattr(args, 'all_bucket_hits', False) and not round2_db:
        bt_cmd.append('--all-bucket-hits')
    if has_subdb:
        bt_cmd += ['-subdb', subdb_dir]
    pepdb = os.path.join(args.db, 'subdb')
    if os.path.isdir(pepdb):
        bt_cmd += ['-pepdb', pepdb]
    if round2_db:
        # 两轮门禁管线: 第二轮模式 — 组统一库取代 MAIN/EX 搜索
        bt_cmd += ['-round2-db', round2_db,
                   '-round2-faa', round2_db[:-5] if round2_db.endswith('.dmnd') else '']
    exdb = ex_families.search_dir(args.db)
    subdb_is_fallback = has_subdb and ex_step2.same_target(subdb_dir, exdb)
    if os.path.isdir(exdb) and not subdb_is_fallback and not round2_db:
        bt_cmd += ['-exdb', exdb]
    taxdump = os.path.join(args.db, 'routinedatabase', 'taxdump')
    if os.path.isdir(taxdump):
        bt_cmd += ['-taxdump', taxdump]
    if getattr(args, 'savestoragespace', False) or hasattr(args, 'family_group'):
        bt_cmd.append('-sss')
    if is_flank:
        bt_cmd.append('--search-only')
    # ---- prefilter 挂钩 (hU/AI/CHS 预筛): EX 搜索完成后、建树前由 buildtree 调用 ----
    #      仅在 -prefilter on 且非 flanking(--search-only) 时启用
    if not is_flank and not os.path.isfile(os.path.join(os.path.dirname(subdb_dir), 'round2', 'early-gates.json')) and str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes'):
        prefilter_root = getattr(args, 'prefilter_workdir', args.workdir)
        wname = os.path.basename(prefilter_root.rstrip('/')) or 'prefilter'
        pfdb = str(getattr(args, 'db', ''))
        pfid = str(getattr(args, 'id', '') or '')
        bt_cmd += ['-pf-workdir', str(prefilter_root),
                   '-pf-prefix', wname,
                   '-pf-db', pfdb,
                   '-pf-id', pfid]
        # 桶大小表 (E/m 归一化): <exdb>/subdb/bucket_sizes.tsv, 由 prefilter_bucket_sizes 生成一次
        if os.path.isdir(exdb):
            msize = os.path.join(exdb, 'subdb', 'bucket_sizes.tsv')
            if os.path.isfile(msize):
                bt_cmd += ['-pf-msize', msize]
        bt_cmd += ['-pfhu', str(getattr(args, 'pfhu', 30)),
                   '-pfai', str(getattr(args, 'pfai', 10)),
                   '-pfchs', str(getattr(args, 'pfchs', 90)),
                   '-pfrank', str(getattr(args, 'pfrank', 'kingdom')),
                   '-pfskip', str(getattr(args, 'pfskip', -1))]
        if str(getattr(args, 'pft', '0')) not in ('0', ''):
            bt_cmd += ['-pft', str(args.pft)]
    return bt_cmd


def _probe_th_saturation(args, rep_fa, scandb, subdb_dir, has_subdb):
    """Probe layer: scan the single-case -th saturation point once at startup.

    Runs buildtree for candidate -th in {1,2,4,8,16} (capped by core count) on
    ONE sample subgroup, measuring wall time each. The stopping criterion is the
    wall-curve SLOPE (relative gain vs the previous -th), not an absolute value:
    stop when gain < `probe_gain` (default 5%). Returns the candidate -th; the
    run-time layer then backs it off under concurrency (CPU/I/O saturation).
    """
    ncores = os.cpu_count() or 1
    max_th = getattr(args, 'probe_max_th', 16)
    gain_threshold = getattr(args, 'probe_gain', 0.05)
    budget = max(1, int(getattr(args, 'th', 1)))
    candidates = [t for t in (1, 2, 4, 8, 16) if t <= min(max_th, ncores, budget)]
    if not candidates:
        return getattr(args, 'th', 1)
    probe_dir = os.path.join(args.workdir, '.probe')
    os.makedirs(probe_dir, exist_ok=True)
    times = {}
    for th in candidates:
        out = os.path.join(probe_dir, 'th%d' % th)
        t0 = time.time()
        rc = run(_buildtree_cmd(args, rep_fa, scandb, subdb_dir, has_subdb, out, th),
                 allow_fail=True)
        times[th] = time.time() - t0
        if rc != 0:
            print('[probe] -th %d buildtree failed (rc=%d), stop scanning'
                  % (th, rc), file=sys.stderr)
            break
    best = candidates[0]
    for i in range(1, len(candidates)):
        if candidates[i] not in times or candidates[i - 1] not in times:
            break
        gain = ((times[candidates[i - 1]] - times[candidates[i]])
                / times[candidates[i - 1]])
        print('[probe] -th %d -> %d: %.1fs -> %.1fs (gain %.1f%%)'
              % (candidates[i - 1], candidates[i], times[candidates[i - 1]],
                 times[candidates[i]], gain * 100))
        if gain < gain_threshold:
            break
        best = candidates[i]
    print('[probe] single-case -th saturation point: %d (slope < %.0f%%)'
          % (best, gain_threshold * 100))
    shutil.rmtree(probe_dir, ignore_errors=True)
    return best


_SATURATION_WARNED = False
_SATURATION_WARN_LOCK = threading.Lock()


def _read_linux_cpu_counters():
    """Return aggregate /proc/stat CPU counters (total, idle, iowait)."""
    with open('/proc/stat') as f:
        for line in f:
            fields = line.split()
            if fields and fields[0] == 'cpu':
                # guest and guest_nice are already included in user/nice.
                values = [int(value) for value in fields[1:9]]
                if len(values) < 5:
                    break
                return (sum(values), values[3], values[4])
    raise RuntimeError('could not read aggregate CPU counters from /proc/stat')


def _read_linux_io_pressure():
    """Read Linux PSI I/O stall percentage, if the kernel exposes it."""
    try:
        with open('/proc/pressure/io') as f:
            rows = {}
            for line in f:
                fields = line.split()
                if not fields or fields[0] not in ('some', 'full'):
                    continue
                values = dict(field.split('=', 1) for field in fields[1:]
                              if '=' in field)
                rows[fields[0]] = values
        # `full` measures intervals when all non-idle tasks are stalled. Older
        # kernels may expose only `some`; use it as the available PSI signal.
        for kind in ('full', 'some'):
            if kind in rows and 'avg10' in rows[kind]:
                return float(rows[kind]['avg10'])
    except (OSError, ValueError):
        pass
    return None


def _sample_linux_saturation():
    """Return interval CPU idle and I/O stall percentages."""
    before = _read_linux_cpu_counters()
    time.sleep(1)
    after = _read_linux_cpu_counters()
    total = after[0] - before[0]
    if total <= 0:
        raise RuntimeError('no CPU counter progress in /proc/stat')
    idle = max(0, after[1] - before[1])
    iowait = max(0, after[2] - before[2])
    io_pressure = _read_linux_io_pressure()
    if io_pressure is None:
        # /proc/stat iowait is the portable fallback when PSI is unavailable.
        io_pressure = 100.0 * iowait / total
    return (100.0 * idle / total, io_pressure)


def _sample_macos_saturation():
    """Use macOS top CPU totals and its uninterruptible (stuck) process count.

    Darwin does not expose Linux's per-CPU iowait counter. The stuck-process
    count is therefore an I/O-pressure proxy, scaled by logical CPU count; it
    is intentionally kept separate from the exact Linux iowait measurement.
    """
    top = shutil.which('top') or '/usr/bin/top'
    env = os.environ.copy()
    env['LC_ALL'] = 'C'
    result = subprocess.run([top, '-l', '2', '-n', '1'], capture_output=True,
                            text=True, timeout=8, env=env)
    if result.returncode != 0:
        raise RuntimeError('top exited with status %d' % result.returncode)

    cpu_rows = re.findall(
        r'CPU usage:\s*[\d.]+%\s*user,\s*[\d.]+%\s*sys,\s*([\d.]+)%\s*idle',
        result.stdout, flags=re.IGNORECASE)
    if not cpu_rows:
        raise RuntimeError('could not parse CPU usage from macOS top')
    idle = float(cpu_rows[-1])

    process_rows = re.findall(
        r'Processes:\s*\d+\s+total,\s*\d+\s+running(?:,\s*(\d+)\s+stuck)?',
        result.stdout, flags=re.IGNORECASE)
    io_pressure = None
    if process_rows:
        stuck = int(process_rows[-1] or 0)
        ncores = os.cpu_count() or 1
        io_pressure = min(100.0, 100.0 * stuck / ncores)
    return (idle, io_pressure)


def _sample_saturation():
    """Sample CPU and I/O pressure using native Linux/macOS counters.

    Returns (idle%, I/O-pressure%). Linux uses /proc/stat CPU deltas and prefers
    PSI I/O stall data, with /proc/stat iowait as a compatibility fallback.
    macOS uses `top` CPU idle plus a stuck-process proxy because Darwin has no
    iowait counter. A missing metric is None; sampling errors are reported once
    and never masquerade as an idle machine.
    """
    global _SATURATION_WARNED
    try:
        if sys.platform.startswith('linux'):
            return _sample_linux_saturation()
        if sys.platform == 'darwin':
            return _sample_macos_saturation()
        raise RuntimeError('unsupported platform: %s' % sys.platform)
    except Exception as exc:
        with _SATURATION_WARN_LOCK:
            if not _SATURATION_WARNED:
                print('[throttle] WARNING: CPU/I/O sampler failed (%s); '
                      'adaptive throttling is unavailable until sampling works'
                      % exc, file=sys.stderr)
                _SATURATION_WARNED = True
        return (None, None)


def _throttle_loop(th_state, stop_event, args):
    """Run-time layer: watch node CPU/I/O saturation and back -th off on demand.

    CPU saturated (idle < throttle_cpu_floor of the observed base) or I/O
    pressure above throttle_io_ceiling lowers -th by feedback (halving), never
    a fixed step — the more saturated, the harder it backs off, down to 1.
    """
    cpu_floor = getattr(args, 'throttle_cpu_floor', 0.10)  # idle < 10% of base -> CPU sat
    io_ceiling = getattr(args, 'throttle_io_ceiling', 0.85)
    min_th = 1
    # Baseline: read the idle floor sampled during the probe pass (node relatively
    # idle then); fall back to a quick local sample when the probe did not run.
    base_idle = None
    base_file = os.path.join(args.workdir, '.idle_base')
    if os.path.isfile(base_file):
        try:
            with open(base_file) as f:
                base_idle = int(f.read().strip())
        except (ValueError, OSError):
            pass
    if base_idle is None:
        base_samples = []
        for _ in range(3):
            idle, _io_pressure = _sample_saturation()
            if idle is not None:
                base_samples.append(idle)
            time.sleep(1)
        if base_samples:
            base_idle = max(base_samples)
    if base_idle is None:
        base_idle = 100
    while not stop_event.is_set():
        time.sleep(3)
        idle, io_pressure = _sample_saturation()
        cur = th_state[0]
        if cur <= min_th:
            continue
        cpu_sat = idle is not None and idle < base_idle * cpu_floor
        io_sat = (io_pressure is not None
                  and io_pressure / 100.0 > io_ceiling)
        if cpu_sat or io_sat:
            new_th = max(min_th, cur // 2)
            th_state[0] = new_th
            idle_label = 'n/a' if idle is None else '%d%%' % idle
            io_label = 'n/a' if io_pressure is None else '%d%%' % io_pressure
            print('[throttle] idle=%s(base %d%%) I/O-pressure=%s '
                  '-> -th %d -> %d'
                  % (idle_label, base_idle, io_label, cur, new_th),
                  file=sys.stderr)


@case_tracked(2)
def step2_buildtree(args):
    _guard_finalized(args)
    fd = os.path.join(args.workdir, 'filesdir')
    td = os.path.join(args.workdir, 'treedir')
    os.makedirs(td, exist_ok=True)
    case_n = getattr(args, 'case', 0) or 0
    case_id = getattr(args, 'case_id', 0) or 0

    if case_id:
        marker = os.path.join(td, '.step2_done', 'case%d' % case_id)
        if os.path.isfile(marker):
            os.remove(marker)

    # merge step1's per-case g*/groups.tsv into the global groups.tsv (idempotent).
    # The completeness gate (step1 all DONE) lives at the EVENT boundary now
    # (gate_previous_step in the caller), so here we only merge, never wait.
    merge_step1(args, strict=False)
    groups_dir = args.scandb_dir

    defn_map = {r[0]: r[1] for r in read_qid(args.qid_file)}
    # QID col10 (index 9) gene type: TARGET (default) / FLANKING (singleseq/multiseqs
    # neighbours). FLANKING representatives only run the search (--search-only) and
    # never build a tree. Defensive for legacy 9-column QID files.
    gene_type_map = {r[0]: (r[9] if len(r) > 9 else 'TARGET') for r in read_qid(args.qid_file)}

    # Read the global groups.tsv. Column 4 (written by merge_step1) is the SOURCE HOG
    # group dir that owns this subgroup's scandb — column 1 is a global subgroup index
    # and must not be used as a directory name (12040 HOG groups -> 15938 mmseqs
    # subgroups, so the two numbering spaces diverge and g<row> points at the wrong
    # directory, or at one that does not exist at all).
    groups = []
    legacy_tsv = False
    with open(args.groups_tsv) as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            fld = line.split('\t')
            if len(fld) >= 4 and fld[3].isdigit():
                src = int(fld[3])
            elif len(fld) >= 3:
                src = len(groups)  # legacy 3-column file: fall back to the row index
                legacy_tsv = True
            else:
                continue
            groups.append((fld[1], fld[2].split(','), src))  # (rep, members, src_hog_gid)
    if legacy_tsv:
        print('[step2] WARN: groups.tsv has no source-group column (legacy 3-col file); '
              'scandb lookup falls back to the row index and WILL mismatch once any HOG '
              'group was subdivided. Delete groups.tsv + .merged.step1 and re-merge.',
              file=sys.stderr)

    # --skip-species (BUG-6) filter runs AFTER sharding below (it needs my_gids).

    # Shard by SUBGROUP (one rep gene per subgroup = one tree) for balanced
    # buildtree cost, EXCEPT when chained after step1 in the same case worker
    # (--step 123 / --step 12): step1 only built THIS case's HOG groups' scandb,
    # so step2 must shard by HOG group to inherit it. Standalone --step 2 (step1
    # globally DONE) reads the scandb read-only, so subgroup sharding is safe.
    if _event_includes_step1(args):
        hog_gids = sorted(set(src for _, _, src in groups))
        my_hog_gids = split_cases(hog_gids, case_n, case_id)
        my_hog_set = set(my_hog_gids)
        my_gids = [i for i, (_r, _m, src) in enumerate(groups) if src in my_hog_set]
        if case_id:
            print('[step2] case %d/%d (chained): %d of %d HOG groups (%d subgroups)'
                  % (case_id, case_n, len(my_hog_gids), len(hog_gids), len(my_gids)))
    else:
        all_gids = list(range(len(groups)))
        my_gids = split_cases(all_gids, case_n, case_id)
        if case_id:
            print('[step2] case %d/%d: %d of %d subgroups'
                  % (case_id, case_n, len(my_gids), len(groups)))

    # --skip-species (BUG-6): 物种级失败降级. 子串匹配 rep 名 (如 --skip-species
    # Nosce 会跳过所有 rep 名含 "Nosce" 的 subgroup), 跳过的 subgroup 写入失败清单
    # <workdir>/skipped_species.tsv, 本案例剩余物种继续正常跑; 若全部被跳过则
    # 显式标记 DONE, 不阻塞 require_previous.
    skip_species = [str(x) for x in (getattr(args, 'skip_species', None) or [])]
    if skip_species and my_gids:
        before = len(my_gids)
        kept = []
        skipped = []  # (subgroup_index, matched_pattern)
        for i in my_gids:
            m = next((ss for ss in skip_species if ss and ss in groups[i][0]), None)
            if m:
                skipped.append((i, m))
            else:
                kept.append(i)
        my_gids = kept
        if skipped:
            print('[step2] --skip-species (%s): %d subgroup(s) skipped, %d remaining'
                  % (','.join(skip_species), before - len(my_gids), len(my_gids)))
            # 失败清单: 首行表头用 O_CREAT|O_EXCL 写一次, 后续追加 (多案例并发安全).
            report = os.path.join(args.workdir, 'skipped_species.tsv')
            try:
                report_fd = os.open(report, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
                with os.fdopen(report_fd, 'w') as f:
                    f.write('# subgroup_rep\tn_members\tskip_pattern\n')
            except FileExistsError:
                pass
            except OSError:
                pass
            try:
                with open(report, 'a') as f:
                    for i, m in skipped:
                        f.write('%s\t%d\t%s\n' % (groups[i][0], len(groups[i][1]), m))
            except OSError as e:
                print('[step2] WARN: cannot write %s: %s' % (report, e), file=sys.stderr)
            if not my_gids and case_id:
                # 该案例全部被跳过: 显式标记 DONE 避免 require_previous 卡死
                print('[step2] case %d/%d: all subgroups skipped -> DONE' % (case_id, case_n))
                mark_case_done(args.workdir, 2, case_id)
                return

    # Probe layer (once per run): case_id==1 scans the single-case -th saturation
    # point at startup and writes it to a shared file; every other case reads it
    # (falls back to the user's -th if the probe has not finished). The run-time
    # layer then backs -th off under CPU/I/O saturation, so the probe only needs
    # to find the SINGLE-case optimum — not guess the concurrency behaviour.
    eff_th = getattr(args, 'th', 1)
    probe_file = os.path.join(args.workdir, '.probe_th')
    if (getattr(args, 'probe_step2', False)
            and not getattr(args, 'no_probe', False) and case_id):
        if case_id == 1:
            # Sample the idle floor BEFORE the -th scan (node relatively idle) so the
            # run-time layer's CPU-saturation test is relative to the platform, not a
            # hard-coded value.
            _base_idle_samples = []
            for _ in range(3):
                _i, _io_pressure = _sample_saturation()
                if _i is not None:
                    _base_idle_samples.append(_i)
                time.sleep(1)
            if _base_idle_samples:
                try:
                    with open(os.path.join(args.workdir, '.idle_base'), 'w') as f:
                        f.write(str(round(max(_base_idle_samples))))
                except OSError:
                    pass
            if my_gids:
                _rep, _m, _src = groups[my_gids[0]]
                _gdir = os.path.join(groups_dir, 'g%d' % _src)
                _subdb_dir = os.path.join(_gdir, 'subdb')
                _has_subdb = os.path.isfile(os.path.join(_subdb_dir, 'subdb_list.txt'))
                _scandb = os.path.join(_gdir, 'search_db.faa')
                _rep_fa = os.path.join(fd, _rep)
                if os.path.isfile(_rep_fa):
                    eff_th = _probe_th_saturation(args, _rep_fa, _scandb,
                                                  _subdb_dir, _has_subdb)
                    try:
                        with open(probe_file, 'w') as f:
                            f.write(str(eff_th))
                    except OSError:
                        pass
        else:
            for _ in range(60):  # wait up to ~1 min for the probe result
                if os.path.isfile(probe_file):
                    try:
                        with open(probe_file) as f:
                            eff_th = min(eff_th, max(1, int(f.read().strip())))
                        break
                    except (ValueError, OSError):
                        pass
                time.sleep(1)

    # Run-time layer: a daemon thread samples node CPU/I/O saturation and backs
    # -th off (via th_state) when the node saturates. th_state[0] is the live
    # effective -th that run_one reads; the probe may have already lowered it.
    th_state = [eff_th]
    stop_event = threading.Event()
    throttle_thread = None
    if eff_th > 1 and not getattr(args, 'no_throttle', False):
        throttle_thread = threading.Thread(target=_throttle_loop,
                                           args=(th_state, stop_event, args),
                                           daemon=True)
        throttle_thread.start()

    pj = getattr(args, 'pj', 1) or 1
    s2l_collected = {}  # nid -> defn (short2long, merged once after the parallel pass)
    failed_subgroups = []  # (gid, rep, exit code) of subgroups whose buildtree failed
    collected_gids = []
    batch_threads = max(1, int(th_state[0]))
    # Representatives share the allocation. Unused representative slots can search buckets or flanks.
    lanes_per_rep = max(1, pj // max(1, min(pj, len(my_gids))))

    # EX search uses selected subgroup representatives only. DIAMOND case
    # workers cooperate over phylum buckets in bounded query batches; MMseqs
    # runs per representative in run_one. Tree ownership is unchanged.
    exdb_dir = ex_families.search_dir(args.db)
    use_round2 = str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes')
    round2_gids = [gid for gid in my_gids if use_round2 or gene_type_map.get(groups[gid][0]) == 'FLANKING']
    merged_gids = set(round2_gids)
    ordinary_gids = [gid for gid in my_gids if gid not in merged_gids]
    ex_batch_lookup = {}
    case_ex = getattr(args, 'case_ex_lookup', None)
    if ordinary_gids and case_ex is not None:
        for gid in ordinary_gids:
            rep = groups[gid][0]
            if rep not in case_ex:
                stop_event.set()
                raise RuntimeError('Missing case EX batch entry for ' + str(rep))
            batch_dir, token = case_ex[rep][:2]
            ex_batch_lookup[gid] = (batch_dir, token)
    elif ordinary_gids:
        try:
            ex_batch_lookup = ex_step2.prepare(
                args, groups, ordinary_gids, fd, groups_dir, exdb_dir, BASE_DIR,
                block('buildtree'), run, threads=batch_threads * pj)
        except Exception:
            stop_event.set()
            raise

    round2_lookup = {}
    for gid in round2_gids:
        rep, _members, src_gid = groups[gid]
        round2_lookup[gid] = _round2_input(os.path.join(groups_dir, 'g%d' % src_gid), src_gid, rep)

    def run_one(gid):
        rep, members, src_gid = groups[gid]
        is_flank = gene_type_map.get(rep, 'TARGET') == 'FLANKING'
        rep_fa = os.path.join(fd, rep)
        if not os.path.isfile(rep_fa):
            failed_subgroups.append((gid, rep, 2))
            print('[step2] ERROR: representative seq missing: %s' % rep_fa, file=sys.stderr)
            return {}
        # This subgroup's scandb lives in its SOURCE HOG group dir (g<src_gid>), which
        # is where step1/buildhog wrote it — not in g<row index>.
        gdir = os.path.join(groups_dir, 'g%d' % src_gid)
        subdb_dir = os.path.join(gdir, 'subdb')
        scandb = os.path.join(gdir, 'search_db.faa')
        has_subdb = os.path.isfile(os.path.join(subdb_dir, 'subdb_list.txt'))
        if not os.path.isfile(scandb):
            failed_subgroups.append((gid, rep, 2))
            print('[step2] ERROR: scandb missing for subgroup %d (source group g%d): %s'
                  % (gid, src_gid, scandb), file=sys.stderr)
            return {}
        outdir = os.path.join(args.workdir, 'bt_%d' % gid)
        partial_dir = getattr(args, 'partial_trees_dir', None)
        if partial_dir and os.path.isdir(partial_dir):
            old_proj_p = os.path.join(partial_dir, 'filesdir', 'member_projections', 'g%d.json' % gid)
            if os.path.isfile(old_proj_p):
                try:
                    with open(old_proj_p) as _pfh:
                        old_proj = json.load(_pfh)
                    if (old_proj.get('representative') == rep
                            and old_proj.get('search_evidence_mode') != 'round1_rejected'
                            and old_proj.get('outputs')
                            and all(storage_cleanup.output_available(partial_dir, it) for it in old_proj['outputs'])):
                        for it in old_proj['outputs']:
                            src_out = os.path.join(partial_dir, it['path'])
                            dst_out = os.path.join(args.workdir, it['path'])
                            os.makedirs(os.path.dirname(dst_out), exist_ok=True)
                            if os.path.lexists(dst_out):
                                os.unlink(dst_out)
                            try:
                                os.link(src_out, dst_out)
                            except OSError:
                                shutil.copy2(src_out, dst_out)
                        old_pf_p = os.path.join(partial_dir, 'filesdir', rep + '.prefilter.json')
                        early_file_chk = os.path.join(gdir, 'round2', 'early-gates.json')
                        if os.path.isfile(early_file_chk):
                            with open(early_file_chk) as stream:
                                gate_chk = json.load(stream).get(rep)
                            if gate_chk:
                                ex_step2._publish(os.path.join(fd, rep + '.prefilter.json'), gate_chk)
                        elif os.path.isfile(old_pf_p) and str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes'):
                            shutil.copy2(old_pf_p, os.path.join(fd, rep + '.prefilter.json'))
                        dst_proj_p = os.path.join(fd, 'member_projections', 'g%d.json' % gid)
                        os.makedirs(os.path.dirname(dst_proj_p), exist_ok=True)
                        shutil.copy2(old_proj_p, dst_proj_p)
                        s2l_preserved = {}
                        import family_id_store
                        from pathlib import Path as _P
                        old_db_b = family_id_store.read_scope_table_bytes(_P(partial_dir), 'Database_sequences_id.txt')
                        old_pr_b = family_id_store.read_scope_table_bytes(_P(partial_dir), 'primary.tsv')
                        if old_db_b:
                            pr_nids = {ln.partition(b'\t')[0].decode() for ln in (old_pr_b or b'').splitlines() if ln.strip()}
                            for raw_l in old_db_b.decode('utf-8').splitlines():
                                cols = raw_l.split('\t')
                                if len(cols) >= 2 and cols[0] and cols[0] not in pr_nids:
                                    s2l_preserved[cols[0]] = cols[1]
                        collected_gids.append(gid)
                        print('[step2] group %d: reused existing verified tree for rep=%s (0 rebuild)' % (gid, rep))
                        return s2l_preserved
                except Exception:
                    pass
        early_file = os.path.join(gdir, 'round2', 'early-gates.json')
        if os.path.isfile(early_file):
            with open(early_file) as stream:
                gate = json.load(stream).get(rep)
            if gate and gate['decision'] != 'reject' and getattr(args,'flank_state',None):
                import deferred_flanks
                verdicts = deferred_flanks.check(args.flank_state, members, args, th_state[0], jobs=lanes_per_rep)
                gate['flank_majority'] = verdicts
                if all(v in ('foreign','not_passed') for v in verdicts.values()):
                    gate.update(decision='reject', reason='flank_top5_not_passed')
            if gate:
                evidence_path = os.path.join(fd, rep + '.prefilter.json')
                ex_step2._publish(evidence_path, gate)
                if gate['decision'] == 'reject':
                    output = dict(member=rep, source_query=rep, source=os.path.basename(evidence_path),
                                  path=os.path.relpath(evidence_path,args.workdir),
                                  sha256=storage_cleanup.digest(evidence_path))
                    projection = os.path.join(fd,'member_projections','g%d.json' % gid)
                    os.makedirs(os.path.dirname(projection),exist_ok=True)
                    ex_step2._publish(projection, dict(schema=1,gid=gid,representative=rep,
                        tree_available=False,search_only=False,search_evidence_mode='round1_rejected',
                        members=members,outputs=[output]))
                    if gate.get('core_bypass') or gate.get('reason') == 'step0_core_bypass':
                        print('[prefilter] CORE skip: Step-0 CORE query %s bypassed alignment & tree building' % rep)
                    else:
                        print('[prefilter] GATE skip: no tree for %s' % rep)
                    return {}
        # resume: skip buildtree if this subgroup's tree already exists; the
        # short2long / _2refseq_* / treefile copy below still runs so a --resume
        # pass re-collects without rebuilding every tree.
        already = (getattr(args, 'resume', False) and os.path.isdir(outdir)
                   and os.path.isfile(os.path.join(outdir, '.step2_search_tree_complete.json'))
                   and ((not is_flank and any(f.endswith('.treefile') for f in os.listdir(outdir)))
                        or (is_flank and os.path.isfile(os.path.join(outdir, rep + '_2refseq_merged')))))
        if not already:
            outcome = round2_lookup.get(gid)
            if outcome and outcome['mode'] == 'empty':
                _emit_empty_round2(outdir, rep, outcome)
                print('[step2] validated empty round2 pool: %s; search skipped' % rep)
            else:
                bt_cmd = _buildtree_cmd(args, rep_fa, scandb, subdb_dir, has_subdb,
                                        outdir, th_state[0], is_flank,
                                        round2_db=round2_lookup.get(gid, {}).get('database', ''))
                if outcome and outcome.get('mode') == 'database' and len(my_gids) > 1 and hasattr(args, 'family_group'):
                    bt_cmd.append('--share-round2-target')
                if lanes_per_rep > 1:
                    bt_cmd += ['--bucket-workers', str(th_state[0] * lanes_per_rep)]
                tips = getattr(args, 'tree_queries', {}).get(rep, [rep])
                if len(tips) > 1:
                    os.makedirs(outdir, exist_ok=True)
                    joint_path = os.path.join(outdir, 'joint-input.json')
                    with open(joint_path, 'w') as handle:
                        json.dump({'tips': {n: {'file': os.path.join(fd, n), 'label': defn_map[n]}
                                            for n in tips}, 'member_labels': [defn_map[n] for n in members]}, handle)
                    import runtime_bootstrap
                    if runtime_bootstrap.has_bundled_runtime(BASE_DIR):
                        _, runtime = runtime_bootstrap.load(BASE_DIR)
                        bt_cmd = [str(runtime['main Python']), '-I', *bt_cmd, '--joint-queries', joint_path]
                    else:
                        bt_cmd = [sys.executable, *bt_cmd, '--joint-queries', joint_path]
                if gid in ex_batch_lookup:
                    batch_dir, token = ex_batch_lookup[gid]
                    bt_cmd += ['--batch-exdb-dir', batch_dir,
                               '--ex-batch-query', token, '--ex-batch-target', exdb_dir]
                rc = run(bt_cmd, allow_fail=True)
                if rc != 0:
                    # One subgroup's tree failing must NOT take down the whole --case worker:
                    # a case owns 12-16 subgroups and run() would sys.exit on the first
                    # failure, throwing away every sibling subgroup's work. Record it, keep
                    # going, and report the count at the end (never silently).
                    failed_subgroups.append((gid, rep, rc))
                    print('[step2] ERROR: buildtree failed (exit %d) for subgroup %d rep=%s; '
                          'continuing with this case\'s other subgroups' % (rc, gid, rep),
                          file=sys.stderr)
                    return {}
            ex_step2._publish(os.path.join(outdir, '.step2_search_tree_complete.json'),
                               {'status': 'complete', 'gid': gid, 'representative': rep})
        # Collect this group's short2long locally; merged once after the parallel pass.
        s2l_local = {}
        s2l_file = os.path.join(outdir, 'short2long.tsv')
        if os.path.isfile(s2l_file):
            with open(s2l_file) as f:
                for line in f:
                    line = line.rstrip('\n')
                    if not line:
                        continue
                    cols = line.split('\t')
                    if len(cols) >= 2 and cols[0] not in s2l_local:
                        s2l_local[cols[0]] = cols[1]
        try:
            collected = _collect_subgroup_artifacts(args, gid, rep, members, is_flank, outdir, defn_map)
            if hasattr(args, 'family_group'):
                # The family transaction can replay this subgroup after a crash.
                # Its IDs are in s2l_local and every projected output has a digest.
                projection = os.path.join(fd, 'member_projections', 'g%d.json' % gid)
                with open(projection) as handle:
                    outputs = json.load(handle)['outputs']
                if not outputs or not all(storage_cleanup.output_available(args.workdir, item)
                                          for item in outputs):
                    raise ValueError('Incomplete member outputs for ' + rep)
                shutil.rmtree(outdir)
            if not collected:
                print('[step2] WARN: no tree for representative %s; search evidence retained' % rep, file=sys.stderr)
                return s2l_local
        except (OSError, ValueError, RuntimeError) as exc:
            failed_subgroups.append((gid, rep, 2))
            print('[step2] ERROR: member artifact collection failed for subgroup %d: %s'
                  % (gid, exc), file=sys.stderr)
            return {}
        collected_gids.append(gid)
        print('[step2] group %d: rep=%s, evidence collected for %d member(s)'
              % (gid, rep, len(members)))
        return s2l_local

    try:
        if pj <= 1:
            for gid in my_gids:
                s2l_collected.update(run_one(gid))
        else:
            with ThreadPoolExecutor(max_workers=pj) as ex:
                futs = [ex.submit(run_one, gid) for gid in my_gids]
                for f in futs:
                    s2l_collected.update(f.result())  # propagate exceptions
    finally:
        # Shared EX results can still be in use by other cases and support
        # interrupted-run recovery. Retain them with their input signature.
        stop_event.set()

    # Merge collected short2long (defns from EX hits and others outside scandb) into
    # the global Database_sequences_id.txt once — nestedIn13 needs a lineage mapping
    # for every leaf in the tree; a leaf missing an EX hit yields 0 candidates.
    if s2l_collected:
        merged_dbseq = os.path.join(args.workdir, 'Database_sequences_id.txt')
        have = set()
        if os.path.isfile(merged_dbseq):
            with open(merged_dbseq) as f:
                for line in f:
                    nid = line.split('\t')[0].strip() if line.strip() else ''
                    if nid:
                        have.add(nid)
        new_s2l = [(nid, defn) for nid, defn in sorted(s2l_collected.items()) if nid not in have]
        if new_s2l:
            if os.path.isfile(merged_dbseq) and os.stat(merged_dbseq).st_nlink > 1:
                cow_tmp = merged_dbseq + '.cow.%d' % os.getpid()
                shutil.copyfile(merged_dbseq, cow_tmp)
                with open(cow_tmp, 'a') as o:
                    for nid, defn in new_s2l:
                        o.write('%s\t%s\tNA\tN/A\n' % (nid, defn))
                os.replace(cow_tmp, merged_dbseq)
            else:
                with open(merged_dbseq, 'a') as o:
                    for nid, defn in new_s2l:
                        o.write('%s\t%s\tNA\tN/A\n' % (nid, defn))
        print('[step2] merged short2long -> Database_sequences_id.txt')

    # A failed search must not publish a success marker for downstream steps.
    if failed_subgroups:
        fail_dir = os.path.join(args.workdir, 'treedir', '.step2_failed')
        os.makedirs(fail_dir, exist_ok=True)
        tag = 'case%d' % case_id if case_id else 'all'
        with open(os.path.join(fail_dir, tag), 'w') as o:
            for gid, rep, rc in failed_subgroups:
                o.write('%d\t%s\t%d\n' % (gid, rep, rc))
        print('[step2] %s: %d of %d subgroups FAILED buildtree (see treedir/.step2_failed/%s)'
              % (tag, len(failed_subgroups), len(my_gids), tag), file=sys.stderr)
        sys.exit(1)

    if case_id:
        done_dir = os.path.join(args.workdir, 'treedir', '.step2_done')
        os.makedirs(done_dir, exist_ok=True)
        with open(os.path.join(done_dir, 'case%d' % case_id), 'w') as o:
            o.write('%d groups\n' % len(my_gids))
        print('[step2] case %d/%d done marker written' % (case_id, case_n))

    # The decorator marks DONE before reclaiming these exact directories. A
    # later -sss invocation can use the same receipts after this run omitted it.
    entries = []
    ex_dir = os.path.realpath(ex_families.search_dir(args.db))
    for gid in sorted(collected_gids):
        rep, members, _ = groups[gid]
        entry = _step2_cleanup_entry(args, gid, rep, members,
                                     gene_type_map.get(rep, 'TARGET') == 'FLANKING', defn_map=defn_map)
        if entry:
            entries.append(entry)
    # Global subgroup IDs are not source HOG directory IDs. Reclaim a source
    # only when every subgroup consuming it completed in this worker and has
    # durable-output proof. Sources shared across workers remain for final cleanup.
    entries.extend(_completed_source_subdb_entries(args, groups,
                                                   collected_gids, entries))
    storage_cleanup.record(args.workdir, 2, 'case%d' % case_id if case_id else 'all', entries)


def _completed_source_subdb_entries(args, groups, completed, entries):
    proof_by_gid = {}
    for entry in entries:
        path = entry.get('path', '')
        if path.startswith('bt_') and path[3:].isdigit():
            proof_by_gid[int(path[3:])] = entry.get('outputs', [])
    consumers = {}
    for gid, (_rep, _members, src) in enumerate(groups):
        consumers.setdefault(src, set()).add(gid)
    active = _active_engine(args)
    result = []
    for src, gids in sorted(consumers.items()):
        if not gids.issubset(set(completed)) or not all(proof_by_gid.get(g) for g in gids):
            continue
        outputs = [p for g in sorted(gids) for p in proof_by_gid[g]]
        directory = os.path.join(args.workdir, 'groups', 'g%d' % src, 'subdb')
        if os.path.isdir(directory) and not os.path.islink(directory):
            result.append(storage_cleanup.target(args.workdir, directory, outputs))
        # -sss 增益计划·第三步: 同一"全部消费者完成"门禁下, 登记 round2 池里
        # "非活动引擎"的 mmseqs DB 家族文件 (此前 round2 家族既无模式也无收据)。
        # 活动引擎家族与 search 证据必须保留 (换参数重跑 step2 的续跑基础)。
        if active and active != 'mmseqs':
            round2_dir = os.path.join(args.workdir, 'groups', 'g%d' % src, 'round2')
            if os.path.isdir(round2_dir) and not os.path.islink(round2_dir):
                for name in sorted(os.listdir(round2_dir)):
                    if '.mmseqs' not in name:
                        continue
                    path = os.path.join(round2_dir, name)
                    if not os.path.isfile(path):
                        continue
                    try:
                        result.append(storage_cleanup.target(args.workdir, path, outputs))
                    except OSError as exc:
                        print('[WARN] -sss: step2 mmseqs family %s skipped: %s'
                              % (name, exc), file=sys.stderr)
    return result


# ---------- step 3 ----------
def _sss_step4(args):
    """-sss step4 段 (增益计划第二步): collate 后回收 groups/ 检索证据与
    timeHGT 每事件中间目录; --finalize 时再删 _run/ 归档与 .round1_ex_batches
    缓存并写 .finalized 标记 (之后重跑 step1/2/3 给出可读错误)。

    保留集 (重跑 step4/5 换参数所需): groups/groups.tsv、HGTids.txt、
    HGT_final_info.txt、COREids.txt、filesdir/*.phy.txt 与 top-10 blast、
    各物种 <stem>_dir/{treedir,blastdir,alignmentdir}、Compare/、case_commands/、
    .progress/。
    """
    if not getattr(args, 'savestoragespace', False):
        return
    if not (os.path.isfile(os.path.join(args.workdir, '.merged.step3'))
            and os.path.isfile(os.path.join(args.workdir, 'HGT_final_info.txt'))):
        print('[step4] -sss: .merged.step3/HGT_final_info.txt 缺失, groups/timeHGT 回收推迟',
              file=sys.stderr)
        return
    removed = 0
    # 增益 1 (最大): groups/ 检索证据 — 只留 groups.tsv 路由表
    gdir = os.path.join(args.workdir, 'groups')
    gtsv = os.path.join(gdir, 'groups.tsv')
    if os.path.isfile(gtsv):
        for name in os.listdir(gdir):
            if name == 'groups.tsv':
                continue
            p = os.path.join(gdir, name)
            if os.path.isdir(p) and not os.path.islink(p):
                shutil.rmtree(p, ignore_errors=True)
                removed += 1
            elif os.path.isfile(p) and not os.path.islink(p):
                try:
                    os.remove(p)
                    removed += 1
                except OSError:
                    pass
    # 增益 2: timeHGT/<key>/ 每事件中间目录 (日期已并入 HGT_final_info.txt)
    th = os.path.join(args.workdir, 'timeHGT')
    if os.path.isdir(th):
        for name in os.listdir(th):
            p = os.path.join(th, name)
            if os.path.isdir(p) and not os.path.islink(p):
                shutil.rmtree(p, ignore_errors=True)
                removed += 1
    if removed:
        print('[step4] -sss: reclaimed %d group/timeHGT intermediate(s)' % removed)
    # 增益 3+4 (--finalize 深度清理): EX 证据缓存与冷归档整删, 写定稿标记
    if getattr(args, 'finalize', False):
        removed = 0
        for sub in ('_run', '.round1_ex_batches', 'case_ex_batches'):
            p = os.path.join(args.workdir, sub)
            if os.path.isdir(p) and not os.path.islink(p):
                shutil.rmtree(p, ignore_errors=True)
                removed += 1
        with open(os.path.join(args.workdir, '.finalized'), 'w') as f:
            f.write('finalized=%s\n' % time.strftime('%Y-%m-%d %H:%M:%S'))
        print('[step4] --finalize: removed %d deep archive(s); step1/2/3 evidence finalized'
              % removed)


def _guard_finalized(args):
    """--finalize 之后 step1/2/3 的检索证据已清理: 给出可读错误而非静默失败。"""
    if os.path.isfile(os.path.join(args.workdir, '.finalized')):
        print('[ERR] 该工作目录已 --finalize: step1/2/3 的检索证据 (round1 收据/EX 缓存) '
              '已清理, 换 -cutoff 等参数重跑 step1/2/3 无法断点续跑。\n'
              '      请在新工作目录从 step0 重建, 或确认可放弃后删除 .finalized 标记再重跑。',
              file=sys.stderr)
        sys.exit(2)


@case_tracked(3)
def step3_inferhgt(args):
    _guard_finalized(args)
    """step3 = inferHGT (HGT inference, case-shardable per tree). coregene moved to step0."""
    pj = getattr(args, 'pj', 1) or 1
    cmd = [block('inferHGT'), *homolog_sampling_args(args),
           '-dbpath', args.db,
           '-pp', args.workdir,
           '-fp', args.workdir,
           '-gnm', args.gnm or '',
           '-fl', args.fl or '',
           '-thd', str(args.th * pj),
           '-target', args.target_resolved,
           '-sst', str(getattr(args, 'sst', None) or 'mmseqs')]
    if args.singleseq_mode:
        cmd.append('-singleseq')
    if args.gff3:
        cmd += ['-gff3', args.gff3]
    elif args.gtf:
        cmd += ['-gtf', args.gtf]
    elif args.gff:
        cmd += ['-gff', args.gff]
    if getattr(args, 'nofilter', False):
        cmd.append('--nofilter')
    cmd += ['--root-method', getattr(args, 'root_method', 'mad'),
            '--root-window', str(getattr(args, 'root_window', 0.05))]
    if getattr(args, 'root_outgroup', None):
        cmd += ['--root-outgroup', os.path.abspath(args.root_outgroup)]
    if getattr(args, 'gtdb_tip_taxa', None):
        cmd += ['--gtdb-tip-taxa', os.path.abspath(args.gtdb_tip_taxa)]
    if getattr(args, 'timetree_dir', None):
        cmd += ['--timetree-dir', os.path.abspath(args.timetree_dir)]
    if getattr(args, 'direction_outgroup_assist', False):
        cmd.append('--direction-outgroup-assist')
    if getattr(args, 'direction_local_dtl', False):
        cmd.append('--direction-local-dtl')
    # HGT inference options (forwarded verbatim when user overrides defaults)
    if args.donor is not None:
        cmd += ['-don', args.donor]
    if args.optional is not None:
        cmd += ['-opt', args.optional]
    if args.cutoff != 0.0:
        cmd += ['-cut', str(args.cutoff)]
    if args.ignore:
        cmd += ['-ign', args.ignore]
    # Forward zero-valued overrides too; omission would restore core defaults.
    cmd += ['-ssn', str(args.ssnode), '-asn', str(args.asnode),
            '-ogs', str(args.outgroupsize),
            '-mrn', str(args.minimalReceptorNumber),
            '-mdn', str(args.minimalDonorNumber)]
    # Forward all four finite cutoffs, including an inclusive zero.
    cmd += ['-minAI', str(args.minAI), '-minHU', str(args.minHU),
            '-minHBL', str(args.minHBL), '-minCH', str(args.minCH)]
    import orphan_ai
    cmd += orphan_ai.forward_args(args)
    if args.taxonresolution != 3:
        cmd += ['-txr', str(args.taxonresolution)]
    if getattr(args, 'flank_n', 1) != 1:
        cmd += ['-fn', str(args.flank_n)]
    if args.fat:
        cmd.append('-fat')
    case_n = getattr(args, 'case', 0) or 0
    case_id = getattr(args, 'case_id', 0) or 0
    if case_id:
        # No per-case gate here. step2 is either chained in this SAME event
        # (step2 -> step3 run sequentially in one case worker, so its trees are
        # already in treedir) or, for a standalone --step 3, the EVENT-boundary
        # gate (gate_previous_step in the caller) already verified step2 finished.
        # A wait here would occupy a slot spinning while parallel sibling cases
        # are starved of slots — the exact deadlock this event refactor removes.
        td = os.path.join(args.workdir, 'treedir')
        n_trees = len([f for f in os.listdir(td) if f.endswith('.treefile')]) if os.path.isdir(td) else 0
        print('[step3] %d trees in treedir' % n_trees)
        # Shard by subgroup (one rep gene = one tree) for balanced load, EXCEPT
        # when chained after step2 in the same case worker (--step 123 / --step 23):
        # then shard by HOG group so this case inherits its own step2's trees.
        defn_map = {r[0]: r[1] for r in read_qid(args.qid_file)}
        groups, _legacy = read_groups_tsv(args.groups_tsv)
        chained = _event_includes_step1(args)
        my_trees = set()
        if chained:
            hog_gids = sorted(set(src for _, _, src in groups))
            my_hog_gids = split_cases(hog_gids, case_n, case_id)
            my_hog_set = set(my_hog_gids)
            for _rep, members, src in groups:
                if src in my_hog_set:
                    for m in members:
                        my_trees.add(defn_map.get(m, m) + '.treefile')
        else:
            all_gids = list(range(len(groups)))
            my_gids = split_cases(all_gids, case_n, case_id)
            my_sub_set = set(my_gids)
            for i, (_rep, members, src) in enumerate(groups):
                if i in my_sub_set:
                    for m in members:
                        my_trees.add(defn_map.get(m, m) + '.treefile')
        import step3_shards
        import tree_labels
        tree_labels.ensure_global_bare_nid_backfill(
            args.workdir, args.db, threads=max(1, int(args.th * pj))
        )
        _shard_root, case_td, n_linked = step3_shards.prepare_step3_shard_workspace(
            args.workdir, my_trees, case_id, source_treedir=td
        )
        print('[step3] case %d/%d: %d trees ready (.step3_shards/case%d/treedir)'
              % (case_id, case_n, n_linked, case_id))
        cmd += ['-dir', case_td, '-fp', os.path.join(args.workdir, '.case%d' % case_id)]
        # Per-case final output dir (-fp) must exist before inferHGT writes into it
        # (open(..., 'w') fails on a missing directory). The caller shards here
        # (HOG group when chained, subgroup when standalone) and does NOT pass
        # inferHGT's own --case/--case-id, so inferHGT won't makedirs the .case{X}
        # dir itself (its --case branch is skipped).
        os.makedirs(os.path.join(args.workdir, '.case%d' % case_id), exist_ok=True)
    run(cmd)
    donor_policy.record_case(args)

    if case_id:
        # per-case worker only ran nestedin13c (producing treedir.caseN.From* trees);
        # the shared info.txt + annotation + filter all run in the global step4 pass.
        # Nothing to move out of .case{X}/ here.
        print('[step3] case %d/%d done; filter/annotation deferred to global pass'
              % (case_id, case_n))
        return

    import dual_scope
    dual_scope.run_cohort_lca_scope2(args)

    # paralog merge: count HGT events, not genes (merge WGD/small-scale duplicates).
    dedup_hgt_events(args)

    # --timeHGT: date each HGT event with treePL after inferHGT has screened
    # them. Runs only on the global (non-case) pass, after the per-case
    # HGT_final_info has been merged, so it sees the full event set.
    if getattr(args, 'timehgt', False):
        step3_timehgt(args)
    if getattr(args, 'au_test', False):
        step3_autest(args)


def step3_autest(args):
    """Opt-in post-hoc IQ-TREE AU test of the vertical H0 on final HGT rows (--au-test).

    Runs after event dedup and timeHGT on the complete global HGT_final_info.txt and
    before per-species distribution. Rows lacking alignments or a definable
    constraint are recorded as SKIPPED_* and never fail Step 2.
    """
    threads = getattr(args, 'au_threads', None) or max(1, int(getattr(args, 'th', 1) or 1) * int(getattr(args, 'pj', 1) or 1))
    cmd = [block('auTest'), '-pp', args.workdir, '-fp', args.workdir,
           '--replicates', str(int(getattr(args, 'au_replicates', 10000) or 10000)),
           '--threads', str(threads)]
    run(cmd)


def step3_timehgt(args):
    """date HGT events with treePL (penalized-likelihood molecular clock).

    Uses native rooted gene trees, retained alignments and compatible TimeLine
    crown calibrations. Accepts IQ-TREE or FastTree branch-length trees and
    reports conditional recipient-branch intervals. Runs after global event
    deduplication and before Step 4 collation, including sharded runs.
    """
    cmd = [block('timeHGT'),
           '-dbpath', args.db,
           '-pp', args.workdir,
           '-fp', args.workdir]
    run(cmd)


def _raw_fl_stem(path_str):
    return os.path.splitext(os.path.basename(str(path_str)))[0]


def _sanitize_stem_token(token):
    s = re.sub(r'[^A-Za-z0-9_.-]+', '_', str(token or '').strip()).strip('._')
    return s or 'species'


def _safe_realpath(path_str):
    try:
        return os.path.realpath(str(path_str))
    except OSError:
        return os.path.abspath(str(path_str))


def resolve_fl_stems(fls):
    """Return deterministic, unique `<stem>` names for a `-fl` list.

    - Fast path (100% backward compatible): when all basename stems are already
      unique, return them verbatim with zero changes.
    - Collision path (e.g. standard NCBI `.../assemblies/<GCA_or_GCF_acc>/proteins.faa`
      where multiple entries share basename `proteins`): disambiguate colliding entries
      using their parent directory name (escalating to `<grandparent>_<parent>` or
      `s<idx:02d>_<stem>` if parent names also collide), guaranteeing `len(set(stems)) == len(fls)`.
    """
    items = [str(f) for f in (fls or []) if str(f)]
    if not items:
        return []
    raw = [_raw_fl_stem(f) for f in items]
    if len(set(raw)) == len(raw):
        return raw

    from collections import Counter
    raw_counts = Counter(raw)
    candidates = list(raw)
    parents = []
    grandparents = []
    for f in items:
        abs_f = os.path.abspath(f)
        p_dir = os.path.dirname(abs_f)
        p_name = _sanitize_stem_token(os.path.basename(p_dir)) if p_dir and p_dir != abs_f else ''
        gp_dir = os.path.dirname(p_dir) if p_dir else ''
        gp_name = _sanitize_stem_token(os.path.basename(gp_dir)) if gp_dir and gp_dir != p_dir else ''
        parents.append(p_name)
        grandparents.append(gp_name)

    for i, r in enumerate(raw):
        if raw_counts[r] > 1 and parents[i]:
            candidates[i] = parents[i]

    cand_counts = Counter(candidates)
    if len(cand_counts) < len(items):
        for i, c in enumerate(candidates):
            if cand_counts[c] > 1 and grandparents[i]:
                candidates[i] = '%s_%s' % (grandparents[i], parents[i] or raw[i])

    cand_counts = Counter(candidates)
    if len(cand_counts) < len(items):
        used = set()
        final = []
        for i, c in enumerate(candidates):
            if cand_counts[c] == 1 and c not in used:
                used.add(c)
                final.append(c)
            else:
                tag = 's%02d_%s' % (i + 1, c)
                k = 2
                while tag in used:
                    tag = 's%02d_%d_%s' % (i + 1, k, c)
                    k += 1
                used.add(tag)
                final.append(tag)
        return final

    return candidates


def fl_path_to_stem_map(fls):
    """Map each `-fl` path (raw, abspath, and realpath) to its resolved species stem."""
    items = [str(f) for f in (fls or []) if str(f)]
    stems = resolve_fl_stems(items)
    mapping = {}
    for f, stem in zip(items, stems):
        mapping[f] = stem
        mapping[os.path.abspath(f)] = stem
        mapping[_safe_realpath(f)] = stem
    return mapping


def resolve_fl_path_stem(path_str, fls=None, path_map=None, fallback_map=None):
    """Resolve a single FASTA path (e.g. `Query_sequences_id.txt` col 4) to its species stem."""
    if not path_str or path_str in ('NA', 'N/A'):
        return ''
    p = str(path_str)
    pmap = path_map if path_map is not None else (fl_path_to_stem_map(fls) if fls else {})
    if pmap:
        hit = pmap.get(p) or pmap.get(os.path.abspath(p)) or pmap.get(_safe_realpath(p))
        if hit:
            return hit
    if fallback_map:
        hit = fallback_map.get(p) or fallback_map.get(os.path.abspath(p)) or fallback_map.get(_safe_realpath(p))
        if hit:
            return hit
    return _raw_fl_stem(p)


def qid_nid_species_map(rows, fls=None):
    """Build `{nid: species_stem}` from `Query_sequences_id.txt` rows with duplicate-stem disambiguation."""
    distinct_r3 = list(dict.fromkeys(
        r[3] for r in (rows or []) if len(r) >= 4 and r[3] and r[3] not in ('NA', 'N/A')
    ))
    pmap = fl_path_to_stem_map(fls) if fls else fl_path_to_stem_map(distinct_r3)
    fmap = fl_path_to_stem_map(distinct_r3) if fls else {}
    out = {}
    for r in (rows or []):
        if len(r) < 4 or not r[3] or r[3] in ('NA', 'N/A'):
            continue
        out[r[0]] = resolve_fl_path_stem(r[3], path_map=pmap, fallback_map=fmap)
    return out


def qid_rows_hid_species(rows, fls=None):
    """Build `{shortname: species_stem}` from `Query_sequences_id.txt` rows with duplicate-stem disambiguation."""
    distinct_r3 = list(dict.fromkeys(
        r[3] for r in (rows or []) if len(r) >= 4 and r[3] and r[3] not in ('NA', 'N/A')
    ))
    pmap = fl_path_to_stem_map(fls) if fls else fl_path_to_stem_map(distinct_r3)
    fmap = fl_path_to_stem_map(distinct_r3) if fls else {}
    out = {}
    for r in (rows or []):
        if len(r) < 4 or not r[3] or r[3] in ('NA', 'N/A'):
            continue
        out[r[2]] = resolve_fl_path_stem(r[3], path_map=pmap, fallback_map=fmap)
    return out


def prefilter_core_bypass_enabled(args):
    """True when production `-prefilter on` is active (excluding `--prefilter-only` archive runs)."""
    if getattr(args, 'prefilter_only', False):
        return False
    return str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes')


def _read_core_id_file(path):
    ids = set()
    if not path or not os.path.isfile(path):
        return ids
    with open(path) as fh:
        for raw in fh:
            s = raw.strip()
            if s and not s.startswith('#'):
                ids.add(s.split()[0])
    return ids


def load_step0_core_nids(prepared_dir, rows, fls=None, multi=None):
    """Resolve Step-0 BUSCO `COREids.txt` back to foreground `TARGET` query NIDs (`n__X@@taxid`).

    Preserves strict species isolation in multi-species runs (`<stem>_dir/COREids.txt`
    with `coregene/species_%02d/core_ids.txt` fallback) and never marks `FLANKING` rows.
    """
    prepared_dir = str(prepared_dir) if prepared_dir else ''
    if not prepared_dir or not os.path.isdir(prepared_dir):
        return frozenset()
    row_list = list(rows.values()) if isinstance(rows, dict) else list(rows or ())
    if not row_list:
        return frozenset()
    distinct_r3 = list(dict.fromkeys(
        r[3] for r in row_list if len(r) >= 4 and r[3] and r[3] not in ('NA', 'N/A')
    ))
    if multi is None:
        cg_root = os.path.join(prepared_dir, 'coregene')
        has_multi_cg = os.path.isdir(cg_root) and any(
            d.startswith('species_') for d in os.listdir(cg_root)
        )
        has_sp_dirs = any(
            d.endswith('_dir') and os.path.isfile(os.path.join(prepared_dir, d, 'COREids.txt'))
            for d in os.listdir(prepared_dir)
        )
        root_core = os.path.isfile(os.path.join(prepared_dir, 'COREids.txt'))
        is_multi = bool(
            (fls and len(fls) > 1)
            or len(distinct_r3) > 1
            or has_multi_cg
            or (has_sp_dirs and not root_core)
        )
    else:
        is_multi = bool(multi)

    core_nids = set()
    if is_multi:
        nid_stem = qid_nid_species_map(row_list, fls=fls)
        resolved_stems = resolve_fl_stems(fls) if fls else list(dict.fromkeys(nid_stem.values()))
        core_by_stem = {}
        for si, stem in enumerate(resolved_stems):
            sp_core = os.path.join(prepared_dir, stem + '_dir', 'COREids.txt')
            ids = _read_core_id_file(sp_core)
            if not ids:
                idx_core = os.path.join(prepared_dir, 'coregene', 'species_%02d' % si, 'core_ids.txt')
                ids = _read_core_id_file(idx_core)
            if ids:
                core_by_stem[stem] = ids
        for r in row_list:
            if len(r) < 3:
                continue
            if len(r) > 9 and r[9] == 'FLANKING':
                continue
            stem = nid_stem.get(r[0], '')
            if stem and r[2] in core_by_stem.get(stem, ()):
                core_nids.add(r[0])
    else:
        single_core = _read_core_id_file(os.path.join(prepared_dir, 'COREids.txt'))
        if not single_core:
            single_core = _read_core_id_file(os.path.join(prepared_dir, 'coregene', 'core_ids.txt'))
        if single_core:
            for r in row_list:
                if len(r) < 3:
                    continue
                if len(r) > 9 and r[9] == 'FLANKING':
                    continue
                if r[2] in single_core:
                    core_nids.add(r[0])
    return frozenset(core_nids)


# ---------- step 0: coregene ----------
def step0_coregene(args, lineages=None):
    """coregene — full protein set (-fl) + taxid → COREids (BUSCO complete genes).

    GLOBAL step (step0), never sharded: BUSCO loads its lineage once and yields one
    whole CORE set per species. The resulting COREids.txt stays where it is written
    here; step4 moves/copies it into each species' <stem>_dir when needed.

    CORE is species-specific (Fan Laoshi 2026-08-23): each species has its own
    BUSCO single-copy core set, and HGT-vs-CORE comparison stays within a species.
    Multi-species modes run BUSCO per species and write each species' COREids.txt
    into its own <fl_stem>_dir (never merged across species).

    Species are run in PARALLEL (BUSCO is CPU-bound): the taxdump (~3GB) is parsed
    once here and the resolved -lineage is passed to each coregene process, so none
    of them re-reads nodes/names/merged.dmp. Threads are split across species so the
    total stays ~-th (e.g. -th 8 over 3 species -> 2 each).
    """
    outdir = os.path.join(args.workdir, 'coregene')
    os.makedirs(outdir, exist_ok=True)
    fls = getattr(args, 'fls', None) or [args.fl]
    ids = getattr(args, 'ids', None) or [str(args.id)]
    multi = len(fls) > 1
    stems = resolve_fl_stems(fls)

    if getattr(args, 'resume', False):
        _all_done = True
        for _si, _fl in enumerate(fls):
            if multi:
                _stem = stems[_si]
                _dst = os.path.join(args.workdir, _stem + '_dir', 'COREids.txt')
            else:
                _dst = os.path.join(args.workdir, 'COREids.txt')
            if not (os.path.isfile(_dst) and os.path.getsize(_dst) > 0):
                _all_done = False
                break
        if _all_done:
            print('[step0] SKIP coregene: COREids.txt already exists')
            return

    # Parse the taxonomy once and resolve every species' lineage up front.
    if lineages is None:
        tax = load_lineage_index(args.db)
        lineages = []
        for tid in ids:
            ln = resolve_lineage(tid, args.db, tax=tax)
            if not ln:
                print('[coregene] cannot resolve lineage for taxid %s' % tid, file=sys.stderr)
            lineages.append(ln)

    busco_py = os.path.join(BASE_DIR, 'vendor', 'mac' if sys.platform == 'darwin' else 'linux',
                            'busco_env', 'bin', 'python3.12' if sys.platform == 'darwin' else 'python3.11')
    if not any(lineages) or (not os.path.isfile(busco_py) and os.path.isdir(os.path.join(BASE_DIR, 'vendor'))):
        # Gracefully skip BUSCO when no local odb lineage is installed (e.g. mini_thin_db)
        # or when running without the bundled busco_env; preserve any pre-existing COREids.txt.
        print('[step0] SKIP coregene: no local BUSCO lineage/runtime configured under %s' % args.db)
        for _si, _fl in enumerate(fls):
            _dst = (os.path.join(args.workdir, stems[_si] + '_dir', 'COREids.txt')
                    if multi else os.path.join(args.workdir, 'COREids.txt'))
            os.makedirs(os.path.dirname(_dst), exist_ok=True)
            if not os.path.exists(_dst):
                open(_dst, 'a').close()
        return

    # Split threads across species so parallel BUSCO stays inside the th x pj budget
    # (same total concurrency as every other step: th threads x pj processes).
    n_sp = max(1, len(fls))
    _pj = getattr(args, 'pj', 1) or 1
    th_per = max(1, int(args.th * _pj) // n_sp)

    def _run_one(i, fl, tid, lineage):
        sub_out = os.path.join(outdir, 'species_%02d' % i) if multi else outdir
        os.makedirs(sub_out, exist_ok=True)
        cmd = [block('coregene'), '-prot', fl, '-dbpath', args.db,
               '-outdir', sub_out, '--threads', str(th_per)]
        if lineage:
            cmd += ['-lineage', lineage]
        else:
            cmd += ['-id', str(tid)]
        return sub_out, run(cmd)

    results = {}
    if n_sp > 1:
        with ThreadPoolExecutor(max_workers=min(n_sp, args.th * _pj)) as ex:
            futs = {ex.submit(_run_one, i, fls[i], ids[i], lineages[i]): i
                    for i in range(n_sp)}
            for f in futs:
                i = futs[f]
                sub_out, rc = f.result()
                results[i] = (sub_out, rc)
    else:
        sub_out, rc = _run_one(0, fls[0], ids[0], lineages[0])
        results[0] = (sub_out, rc)

    for i, (fl, tid) in enumerate(zip(fls, ids)):
        sub_out = results[i][0]
        core_out = os.path.join(sub_out, 'core_ids.txt')
        if not (os.path.isfile(core_out) and os.path.getsize(core_out) > 0):
            print('[coregene] WARN: core_ids.txt empty/absent: %s' % core_out,
                  file=sys.stderr)
            continue
        if multi:
            # species-specific CORE → each species' own <fl_stem>_dir/COREids.txt
            stem = stems[i]
            dst = os.path.join(args.workdir, stem + '_dir', 'COREids.txt')
            os.makedirs(os.path.dirname(dst), exist_ok=True)
        else:
            dst = os.path.join(args.workdir, 'COREids.txt')
        shutil.copy(core_out, dst)
        with open(dst) as f:
            n = sum(1 for _ in f)
        print('[coregene] COREids.txt <- %d genes (%s)' % (n, dst))


# ---------- step 3c: HGT event dedup (paralog merge) ----------
def dedup_hgt_events(args):
    """Merge HGT paralogs from one event into one event (count events, not genes).

    Key = (species taxid, donor node, HOG). HGT genes sharing this key are
    paralogs (WGD / small-scale duplication) of a single ancestral HGT, so they
    count as ONE event. Reuses the OMAmer HOG grouping already stored in
    Query_sequences_id.txt (no new orthology inference).
    """
    qid = os.path.join(args.workdir, 'Query_sequences_id.txt')
    hgt_info = os.path.join(args.workdir, 'HGT_final_info.txt')
    if not os.path.isfile(hgt_info) or not os.path.isfile(qid):
        return

    # GeneName/hid -> (taxid, HOG) from QID (col1=GeneName, col2=hid, col6=HOG)
    hid2info = {}
    long2info = {}
    with open(qid) as f:
        for line in f:
            fld = line.rstrip('\n').split('\t')
            if len(fld) < 8 or not fld[0] or fld[0].startswith('#'):
                continue
            nid, longname, hid, hog = fld[0], fld[1], fld[2], fld[6]
            taxid = nid.rsplit('@@', 1)[-1] if '@@' in nid else nid
            entry = (taxid, hog if hog and hog != 'NA' else 'NA')
            long2info[longname] = entry
            hid2info[hid] = entry

    # group HGT genes by (taxid, donor, HOG)
    events = {}          # key -> representative hid
    n_hgt_genes = 0
    with open(hgt_info) as f:
        info_columns = {c.lstrip('#'): i for i, c in enumerate(f.readline().rstrip('\n').split('\t'))}
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            fld = line.split('\t')
            if len(fld) < 4:
                continue
            genename = fld[info_columns.get('GeneName', 0)]
            shortname = fld[info_columns.get('Shortname', 1)]   # Shortname = hid
            role = fld[info_columns.get('Role', 2)] if len(fld) > info_columns.get('Role', 2) else 'unresolved'
            donor = fld[info_columns.get('DonorNode', 3)]
            info = long2info.get(genename) or hid2info.get(shortname)
            if not info:
                continue
            taxid, hog = info
            n_hgt_genes += 1
            # Unknown directions must not merge unrelated candidates through
            # a shared NA donor label. Keep them as separate gene candidates.
            if role not in ('asReceptor', 'asDonor') or donor in ('', 'NA', '.'):
                donor = 'unresolved:' + shortname
            key = (taxid, donor, hog)
            if key not in events:
                events[key] = shortname

    out = os.path.join(args.workdir, 'HGT_events.txt')
    with open(out, 'w') as o:
        for key in sorted(events):
            o.write(events[key] + '\n')
    print('[step3] HGT event dedup: %d genes -> %d events (key=taxid+donor+HOG)'
          % (n_hgt_genes, len(events)))


def _dual_scope_policy_entry(args):
    import presets
    lca = presets.resolve_run_cohort_lca(args)
    if lca is None:
        return {}
    return {'dual_scope': {'lca_taxid': int(lca.taxid), 'lca_name': str(lca.name)}}


def _step3_filter_policy(args):
    return {'donor_policy': donor_policy.signature(args),
            'flank_hit_policy': 'round2-best-bits-outward-v2',
            'flank_locus_policy': FLANK_LOCUS_POLICY,
            'metric_cutoff_policy': 'finite-inclusive-zero-active-v1',
            'flank_n': int(getattr(args, 'flank_n', 1)),
            'taxonresolution': int(getattr(args, 'taxonresolution', 3)),
            'nofilter': bool(getattr(args, 'nofilter', False)),
            'thresholds': {k: float(getattr(args, k, 0.0)) for k in ('minAI','minHU','minHBL','minCH')},
            **_orphan_policy_entry(args),
            **_dual_scope_policy_entry(args)}


def _orphan_policy_entry(args):
    import orphan_ai
    sig = orphan_ai.policy_signature(args)
    return {'orphan_ai': sig} if sig else {}


def _completed_step3_filter(args, marker):
    if not os.path.isfile(marker):
        return False
    try:
        with open(marker + '.policy.json') as f:
            previous = json.load(f)
    except (OSError, ValueError):
        previous = None
    if previous != _step3_filter_policy(args):
        raise RuntimeError('Completed global Step3 filter has an older or different donor/recipient/flank/threshold policy. '
            'Its .merged.step3 marker is not valid for the current rules. Preserve the existing '
            'results; re-filter the saved Step23 candidate evidence in a separate workdir. '
            'Do not re-submit tree cases or delete this marker blindly.')
    return True


def _autest_after_completed_merge(args):
    """--au-test is post-hoc: add it to an already merged run without re-filtering."""
    if getattr(args, 'au_test', False) and not os.path.isfile(os.path.join(args.workdir, 'HGT_au_test_summary.tsv')):
        step3_autest(args)


def merge_step3(args):
    """Run the global step4 pass (info.txt + annotation + filter) + dedup after sharded step3.

    Idempotent + atomic (marker + mkdir lock). Only acts when step3 was split
    (--case); single-node step3 already ran the filter + dedup inline.
    """
    case_n = getattr(args, 'case', 0) or 0
    workdir = args.workdir
    if not case_n:
        # step4 (or any next step) run WITHOUT --case: use step3's ACTUAL case
        # count (progress files) so the merge happens even when some step3 cases
        # failed — globbing per-case output files would undercount and skip the
        # gate for the dead cases.
        case_n = step_case_count(workdir, 3)
        if not case_n:
            return
    marker = os.path.join(workdir, '.merged.step3')
    if _completed_step3_filter(args, marker) and not getattr(args, 'force', False):
        _autest_after_completed_merge(args)
        return
    lock = os.path.join(workdir, '.merge.step3.lock')
    if not _try_acquire_merge_lock(lock):
        for _ in range(600):
            if _completed_step3_filter(args, marker) and not getattr(args, 'force', False):
                return
            time.sleep(1)
        print('[ERR] merge step3: timed out waiting for another case', file=sys.stderr)
        sys.exit(2)
    stop = _start_heartbeat(lock)
    try:
        force = getattr(args, 'force', False)
        failed, incomplete = check_step_complete(workdir, 3, case_n)
        if (failed or incomplete) and not force:
            for cid, cmd, err in failed:
                print('[ERR] step3 case %d FAILED%s'
                      % (cid, (': ' + err) if err else ''), file=sys.stderr)
                if cmd:
                    print('[ERR]   rerun: %s' % cmd, file=sys.stderr)
            if incomplete:
                print('[ERR] step3 case(s) not finished: %s'
                      % ','.join(map(str, incomplete)), file=sys.stderr)
            print('[ERR] step3 incomplete; merge blocked. '
                  'Rerun the listed cases, or pass --force.', file=sys.stderr)
            sys.exit(2)
        if (failed or incomplete) and force:
            print('[WARN] step3 incomplete (%d failed, %d unfinished); '
                  '--force: running global pass on finished cases only'
                  % (len(failed), len(incomplete)), file=sys.stderr)
        donor_policy.require_cases(args, case_n)
        import step3_shards
        coll = step3_shards.collate_step3_shards(workdir, case_n=case_n, allow_incomplete=force)
        if coll.get('collated'):
            print('[step3] collated %d isolated shard(s) (%s): %d candidate row(s) -> HGT_%s.info.txt'
                  % (coll.get('cases', 0), coll.get('mode', ''), coll.get('info_rows', 0),
                     step3_shards.hgt_stem(workdir)))
        # Global pass: build the shared HGT_<stem>.info.txt + Swiss-Prot annotation
        # and run the filter ONCE. Per-case workers only produced isolated per-shard
        # candidate outputs — the filter needs the full merged candidate set + global
        # GFF/blast maps, so it runs here.
        step4_annotate(args)
        import dual_scope
        dual_scope.run_cohort_lca_scope2(args)
        # Dedup paralogs into HGT events (needs the merged HGT_final_info.txt).
        dedup_hgt_events(args)
        # Match the non-sharded Step 3 order. Keep the merge marker absent on
        # dating failure so a retry cannot silently skip the requested work.
        if getattr(args, 'timehgt', False):
            step3_timehgt(args)
        if getattr(args, 'au_test', False):
            step3_autest(args)
        with open(marker + '.policy.json.tmp', 'w') as f:
            json.dump(_step3_filter_policy(args), f, sort_keys=True)
        os.replace(marker + '.policy.json.tmp', marker + '.policy.json')
        open(marker, 'w').close()
    finally:
        stop.set()
        _release_merge_lock(lock)


# ---------- step 4 ----------
def step4_annotate(args):
    """Global pass (sharded step3 only): build the shared info.txt + annotation and run the filter ONCE.

    Per-case step3 workers only ran nestedin13c (producing treedir.caseN.From*
    candidate trees) and wrote NO HGT outputs — the filter needs the full merged
    candidate set plus the global GFF/blast maps, so it runs here, after every case
    has finished. Single-node step3 already did all of this inline (is_case_shard
    False), so this is a no-op there (case_n == 0).
    """
    case_n = getattr(args, 'case', 0) or 0
    if not case_n:
        case_n = step_case_count(args.workdir, 3)
        if not case_n:
            return
    cmd = [block('inferHGT'), *homolog_sampling_args(args),
           '-dbpath', args.db,
           '-pp', args.workdir,
           '-gnm', args.gnm or '',
           '-fl', args.fl or '',
           '-target', args.target_resolved]
    if args.singleseq_mode:
        cmd.append('-singleseq')
    if args.gff3:
        cmd += ['-gff3', args.gff3]
    elif args.gtf:
        cmd += ['-gtf', args.gtf]
    elif args.gff:
        cmd += ['-gff', args.gff]
    if getattr(args, 'nofilter', False):
        cmd.append('--nofilter')
    if args.taxonresolution != 3:
        cmd += ['-txr', str(args.taxonresolution)]
    if getattr(args, 'flank_n', 1) != 1:
        cmd += ['-fn', str(args.flank_n)]
    for name in ('minAI', 'minHU', 'minHBL', 'minCH'):
        value = getattr(args, name, 0.0)
        if value != 0.0:
            cmd += ['-' + name, str(value)]
    import orphan_ai
    cmd += orphan_ai.forward_args(args)
    if getattr(args, 'gtdb_tip_taxa', None):
        cmd += ['--gtdb-tip-taxa', os.path.abspath(args.gtdb_tip_taxa)]
    if getattr(args, 'timetree_dir', None):
        cmd += ['--timetree-dir', os.path.abspath(args.timetree_dir)]
    if getattr(args, 'direction_outgroup_assist', False):
        cmd.append('--direction-outgroup-assist')
    if getattr(args, 'direction_local_dtl', False):
        cmd.append('--direction-local-dtl')
    cmd += ['-thd', str(max(1,args.th*args.pj)), '-sst', args.sst]
    cmd.append('--annotate-only')
    run(cmd)


def step4_annotate_flank_species(args, species_index):
    """Distributed per-species flank pre-screening worker (1-based species index).

    Resolves Swiss-Prot Frontier + on-demand flanking_blast strictly inside an
    isolated per-species workspace (<workdir>/.flank_species/<key>/) without
    touching shared global candidate tables, so all M species can run concurrently
    across M cluster nodes prior to --step2-part annotate / merge.
    """
    cmd = [block('inferHGT'), *homolog_sampling_args(args),
           '-dbpath', args.db,
           '-pp', args.workdir,
           '-gnm', args.gnm or '',
           '-fl', args.fl or '',
           '-target', getattr(args, 'target_resolved', '') or '']
    if getattr(args, 'singleseq_mode', False):
        cmd.append('-singleseq')
    if args.gff3:
        cmd += ['-gff3', args.gff3]
    elif args.gtf:
        cmd += ['-gtf', args.gtf]
    elif args.gff:
        cmd += ['-gff', args.gff]
    if getattr(args, 'nofilter', False):
        cmd.append('--nofilter')
    if args.taxonresolution != 3:
        cmd += ['-txr', str(args.taxonresolution)]
    if getattr(args, 'flank_n', 1) != 1:
        cmd += ['-fn', str(args.flank_n)]
    for name in ('minAI', 'minHU', 'minHBL', 'minCH'):
        value = getattr(args, name, 0.0)
        if value != 0.0:
            cmd += ['-' + name, str(value)]
    import orphan_ai
    cmd += orphan_ai.forward_args(args)
    cmd += ['-thd', str(max(1, args.th * args.pj)), '-sst', args.sst,
            '--annotate-only', '--flank-only-species', str(int(species_index))]
    run(cmd)


def step4_codonusage(args):
    try:
        merge_step3(args)
        hgtids = os.path.join(args.workdir, 'HGTids.txt')
        coreids = os.path.join(args.workdir, 'COREids.txt')
        if not os.path.isfile(hgtids) or os.path.getsize(hgtids) == 0:
            print('[step4] SKIP: no HGT genes (HGTids.txt empty)')
            return
        if not os.path.isfile(coreids):
            print('[ERR] COREids.txt not found: %s' % coreids, file=sys.stderr)
            sys.exit(2)
        cmd = [block('codonUsage'), '-gnm', args.gnm or '',
               '-hgt-ids', hgtids, '-core-ids', coreids,
               '-outdir', os.path.join(args.workdir, 'Codon_usage'),
               '--threads', str(max(1,args.th*args.pj))]
        # codonUsage only accepts -gff3; pass -gff3/-gtf/-gff uniformly as gff3 (the .gff file is actually GFF3 format)
        gff = args.gff3 or args.gtf or args.gff
        if gff:
            cmd += ['-gff3', gff]
        hgtinfo = os.path.join(args.workdir, 'HGT_final_info.txt')
        if os.path.isfile(hgtinfo):
            cmd += ['-hgt-info', hgtinfo]
        if getattr(args, 'db', ''):
            cmd += ['-dbpath', args.db]
        run(cmd)

    except SystemExit as e:
        print(f"[WARN] step4_codonusage non-fatal skip ({e})", flush=True)

def step4_compare(args):
    try:
        """compare — multi-dimensional gene feature comparison of HGT vs CORE (five-class classification)."""
        hgtids = os.path.join(args.workdir, 'HGTids.txt')
        coreids = os.path.join(args.workdir, 'COREids.txt')
        if not os.path.isfile(hgtids) or os.path.getsize(hgtids) == 0:
            print('[step4] SKIP compare: no HGT genes (HGTids.txt empty)')
            return
        if not os.path.isfile(coreids):
            print('[ERR] COREids.txt not found: %s' % coreids, file=sys.stderr)
            sys.exit(2)
        cmd = [block('compare'), '-gnm', args.gnm or '',
               '-prot', args.fl,
               '-hgt-ids', hgtids, '-core-ids', coreids,
               '-dbpath', args.db,
               '-outdir', os.path.join(args.workdir, 'Compare'),
               '-threads', str(args.th * getattr(args, 'pj', 1))]
        hgtinfo = os.path.join(args.workdir, 'HGT_final_info.txt')
        if os.path.isfile(hgtinfo):
            cmd += ['-hgt-info', hgtinfo]
        rd = os.path.join(args.db, 'routinedatabase')
        pfam = getattr(args, 'pfam_db', '') or os.path.join(rd if os.path.isdir(rd) else args.db, 'pfam', 'Pfam.hmm')
        if os.path.isfile(pfam):
            cmd += ['-pfam', pfam]
        if args.gff3:
            cmd += ['-gff3', args.gff3]
        elif args.gtf:
            cmd += ['-gtf', args.gtf]
        elif args.gff:
            cmd += ['-gff', args.gff]
        run(cmd)

        from functional_enrichment import prepare as prepare_enrichment
        prepare_enrichment(args)

    except (SystemExit, Exception) as e:
        print(f"[WARN] step4_compare(a non-fatal skip ({e})", flush=True)

def step4_intron(args):
    try:
        """intron — intron extraction + HGT vs CORE comparison (five-class classification)."""
        hgtids = os.path.join(args.workdir, 'HGTids.txt')
        coreids = os.path.join(args.workdir, 'COREids.txt')
        if not os.path.isfile(hgtids) or os.path.getsize(hgtids) == 0:
            print('[step4] SKIP intron: no HGT genes (HGTids.txt empty)')
            return
        if not os.path.isfile(coreids):
            print('[ERR] COREids.txt not found: %s' % coreids, file=sys.stderr)
            sys.exit(2)
        gff = args.gff3 or args.gtf or args.gff
        cmd = [block('intron'), '--gff3', gff or '',
               '--genome', args.gnm or '',
               '--hgt-ids', hgtids, '--core-ids', coreids,
               '--outdir', os.path.join(args.workdir, 'Intron'),
               '--threads', str(args.th * getattr(args, 'pj', 1))]
        hgtinfo = os.path.join(args.workdir, 'HGT_final_info.txt')
        if os.path.isfile(hgtinfo):
            cmd += ['--hgt-info', hgtinfo]
        if getattr(args, 'db', ''):
            cmd += ['--dbpath', args.db]
        run(cmd)


    # ---------- step4 collate (run-time file organization, port of ResultStructureCollation.pl) ----------
    except (SystemExit, Exception) as e:
        print(f"[WARN] step4_intron(ar non-fatal skip ({e})", flush=True)

def _read_id_maps(args):
    """nid -> longid (3-term defn) and nid -> shortid (orig hid) from the QID + Database_sequences_id.txt.

    QID is 9-column (col0=nid, col1=longid, col2=shortid); Database_sequences_id.txt
    is nid<TAB>longid and adds leaf defns the QID never saw (EX hits outside the scandb).
    """
    nid2long = {}
    nid2short = {}
    for r in read_qid(args.qid_file):
        nid2long.setdefault(r[0], r[1])
        nid2short.setdefault(r[0], r[2])
    dbseq = os.path.join(args.workdir, 'Database_sequences_id.txt')
    if os.path.isfile(dbseq):
        with open(dbseq) as f:
            for line in f:
                fld = line.rstrip('\n').split('\t')
                if len(fld) >= 2 and fld[0] and fld[0] not in nid2long:
                    nid2long[fld[0]] = fld[1]
    long2nid = {}
    for nid, longid in nid2long.items():
        long2nid.setdefault(longid, nid)
    return nid2long, nid2short, long2nid


def _collate_alignment(src, dst, nid2long):
    """Convert one relaxed-phylip .phy.txt into a FASTA .fas with real long IDs.

    buildtree writes phylip IDs with '--' (see the @@ -> -- rewrite in run_tree);
    map each back to its real 3-term defn via nid2long, exactly as the Perl collator.
    The relaxed-phylip header line ('<N> <L>') has no 'n_' token, so it is skipped.
    """
    with open(src) as f, open(dst, 'w') as o:
        for line in f:
            m = re.match(r'(n_\S+)\s+(\S+)', line)
            if not m:
                continue
            nuid = m.group(1).replace('--', '@@')
            o.write('>%s\n%s\n' % (nid2long.get(nuid, nuid), m.group(2)))




def _trim_blast_text_top10(path):
    """Keep only the top-10 alignment blocks per query (by 'Score = X bits').

    Blocks are '>' subject lines plus their following lines until the next '>'
    or 'Query=' line. Retention keeps flank-n retuning cheap: 10 best hits per
    locus are enough evidence and no re-search is needed later (Fan Laoshi).
    """
    if not os.path.isfile(path):
        return
    sections = []  # (query_line, [(score, block_lines)])
    cur_query = None
    cur_block = None
    cur_score = None
    def flush_block():
        nonlocal cur_block, cur_score
        if cur_block is not None:
            if not sections:
                # 无 'Query=' 行的纯块格式 (ex.text 批搜索输出): 视为单一隐式查询节
                sections.append([None, []])
            sections[-1][1].append((cur_score if cur_score is not None else -1.0, cur_block))
        cur_block, cur_score = None, None
    def flush_query():
        nonlocal cur_query
        flush_block()
        cur_query = None
    lines_out = []
    with open(path) as f:
        for line in f:
            raw = line.rstrip('\n')
            if raw.startswith('Query='):
                flush_query()
                sections.append([raw, []])
                cur_query = raw
                continue
            if raw.startswith('>'):
                flush_block()
                cur_block = [raw]
                cur_score = -1.0
                continue
            if cur_block is not None:
                m = re.match(r'Score\s*=\s*([0-9.eE+-]+)', raw)
                if m:
                    try:
                        cur_score = float(m.group(1))
                    except ValueError:
                        pass
                cur_block.append(raw)
            else:
                # 非块内容 (Query= 之后 / 空行): 丢弃, 只保留比对块
                continue
        flush_block()
    with open(path, 'w') as f:
        for query_line, blocks in sections:
            if query_line is not None:
                f.write(query_line + '\n')
            blocks.sort(key=lambda x: -x[0])
            for _, blk in blocks[:10]:
                f.write('\n'.join(blk) + '\n')

def _collate_blast(src, dst, nid2long, append):
    """Convert one _2refseq_* BLASTP text into <realname>.blast.out, rewriting nids to long IDs.

    Rewrites the 'Query= <nid>' line and every '><nid> …' subject line; every other
    line (Score/Expect/alignments) is copied verbatim, as the Perl collator does.
    """
    mode = 'a' if append else 'w'
    with open(src) as f, open(dst, mode) as o:
        for line in f:
            line = line.rstrip('\n')
            m = re.match(r'(Query=\s+)(\S+)', line)
            if m:
                q = m.group(2).replace('--', '@@')
                o.write('%s%s\n' % (m.group(1), nid2long.get(q, q)))
                continue
            m = re.match(r'>(n_\S+)(.*)$', line)
            if m:
                s = m.group(1).replace('--', '@@')
                o.write('>%s%s\n' % (nid2long.get(s, s), m.group(2)))
                continue
            o.write(line + '\n')


def step4_collate(args):
    """Collate only when prior workers are inactive and have no recorded failure."""
    cleanup_completed_steps(args, before_step=4)
    with contextlib.ExitStack() as locks:
        for step in (1, 2, 3):
            acquired = locks.enter_context(storage_cleanup.step_lock(args.workdir, step, exclusive=True))
            progress = os.path.join(args.workdir, '.progress', 'step%d' % step)
            tags = [name for name in os.listdir(progress)
                    if re.fullmatch(r'all|case[1-9][0-9]*', name)] if os.path.isdir(progress) else []
            if not acquired or any(_cleanup_status(args.workdir, step, tag) != 'DONE' for tag in tags):
                print('[WARN] step4 collation deferred: step%d has active or unfinished workers; '
                      'their inputs and diagnostics are retained' % step, file=sys.stderr)
                return
        _step4_collate_unlocked(args)


def _step4_collate_unlocked(args):
    """Collate run-time files into per-species treedir/blastdir/alignmentdir, archive intermediates to _run/.

    Port of ResultStructureCollation.pl adapted to hgtstart3's layout: filesdir/treedir
    are SHARED across species (HOG clustering crosses species) while final results are
    distributed per species via hid_species, so each file is routed to its own species'
    <stem>_dir. Unlike the Perl original (which deleted *info*/*scan/*fa.txt), intermediate
    files are ARCHIVED to <workdir>/_run/ and kept (Fan Laoshi).
    """
    fd = os.path.join(args.workdir, 'filesdir')
    td = os.path.join(args.workdir, 'treedir')
    if not os.path.isdir(fd) and not os.path.isdir(td):
        return
    nid2long, nid2short, long2nid = _read_id_maps(args)
    nid_to_species, _, short_to_species, _ = _query_species_maps(args)
    multi = _is_multi_species_args(args)

    # destination roots: per-species <stem>_dir (multi) or the workdir itself (single)
    if multi:
        roots = {s: os.path.join(args.workdir, s + '_dir') for s in species_stems(args)}
    else:
        roots = {None: args.workdir}

    def stem_of_nid(nid):
        if not multi:
            return None
        return nid_to_species.get(nid) or short_to_species.get(nid2short.get(nid, ''))

    for root in roots.values():
        for sub in ('treedir', 'blastdir', 'alignmentdir'):
            os.makedirs(os.path.join(root, sub), exist_ok=True)
    archive = os.path.join(args.workdir, '_run')
    os.makedirs(archive, exist_ok=True)
    collated = []
    req_threads = max(1, int((getattr(args, 'th', 1) or 1) * (getattr(args, 'pj', 1) or 1)))
    io_workers = min(max(req_threads, min(16, os.cpu_count() or 1)), 32)

    candidate_sources = []
    if os.path.isdir(fd):
        for name in sorted(os.listdir(fd)):
            p = os.path.join(fd, name)
            if os.path.isfile(p) and not os.path.islink(p):
                candidate_sources.append(p)
    if os.path.isdir(td):
        for name in sorted(os.listdir(td)):
            if name.endswith('.treefile'):
                p = os.path.join(td, name)
                if os.path.isfile(p) and not os.path.islink(p):
                    candidate_sources.append(p)
    pre_proofs = storage_cleanup.proof_many(args.workdir, candidate_sources, workers=io_workers, ignore_errors=True)

    def remember(source, destination):
        item = pre_proofs.get(source)
        if item is None:
            try:
                item = storage_cleanup.proof(args.workdir, source)
            except OSError:
                return  # Unproven paths never authorize retrospective cleanup.
        collated.append((item['path'], item, destination))

    # --- filesdir: alignment + blast -> per-species; everything else -> _run/ ---
    if os.path.isdir(fd):
        hmm_files, ex_files = [], []
        for name in sorted(os.listdir(fd)):
            src = os.path.join(fd, name)
            if not os.path.isfile(src):
                continue
            m = re.match(r'(n__\d+@@\d+)\.phy\.txt$', name)
            if m:
                nid = m.group(1)
                root = roots.get(stem_of_nid(nid))
                if root is None:
                    remember(src, os.path.join(archive, name))
                    shutil.move(src, os.path.join(archive, name))
                    continue
                short = nid2short.get(nid, nid)
                remember(src, os.path.join(root, 'alignmentdir', short + '.fas'))
                _collate_alignment(src, os.path.join(root, 'alignmentdir', short + '.fas'), nid2long)
                os.remove(src)
                continue
            m = re.match(r'(n__\d+@@\d+)_2refseq_(hmm|ex)$', name)
            if m:
                (hmm_files if m.group(2) == 'hmm' else ex_files).append((m.group(1), src))
                continue
            remember(src, os.path.join(archive, name))
            shutil.move(src, os.path.join(archive, name))
        # hmm writes first (truncate), ex appends, so each .blast.out is hmm+ex merged
        for nid, src, kind in [(n, s, 'hmm') for n, s in hmm_files] + \
                              [(n, s, 'ex') for n, s in ex_files]:
            root = roots.get(stem_of_nid(nid))
            short = nid2short.get(nid, nid)
            if root is not None:
                dst = os.path.join(root, 'blastdir', short + '.blast.out')
                remember(src, dst)
                _collate_blast(src, dst, nid2long, append=(kind == 'ex'))
            # 侧翼/候选 blast 证据: 保留 top-10 比对在 filesdir, 供以后调整 flank-n 时复用 (Fan Laoshi 2026-11)
            _trim_blast_text_top10(src)
        for nid, src, kind in [(n, s, 'hmm') for n, s in hmm_files] + \
                              [(n, s, 'ex') for n, s in ex_files]:
            root = roots.get(stem_of_nid(nid))
            if root is None:
                continue
            short = nid2short.get(nid, nid)
            dst = os.path.join(root, 'blastdir', short + '.blast.out')
            _trim_blast_text_top10(dst)

    # --- treedir: *.treefile -> per-species treedir (single-species: already there) ---
    if os.path.isdir(td):
        for name in sorted(os.listdir(td)):
            if not name.endswith('.treefile'):
                continue
            src = os.path.join(td, name)
            if not os.path.isfile(src):
                continue
            stem = None
            if multi:
                longid = name[:-len('.treefile')]
                nid = long2nid.get(longid)
                if nid is None and longid in nid2short:
                    nid = longid  # tree named by nid directly (defn_map fallback)
                stem = stem_of_nid(nid) if nid else None
            root = roots.get(stem)
            dst_dir = os.path.join(root, 'treedir') if root is not None else archive
            if os.path.dirname(src) == dst_dir:
                continue
            remember(src, os.path.join(dst_dir, name))
            shutil.move(src, os.path.join(dst_dir, name))

    # Archive only a fully completed step, without racing a rerunning worker.
    progress = os.path.join(args.workdir, '.progress', 'step2')
    tags = [name for name in os.listdir(progress)
            if re.fullmatch(r'all|case[1-9][0-9]*', name)] if os.path.isdir(progress) else []
    if tags:
        for name in sorted(os.listdir(args.workdir)):
            p = os.path.join(args.workdir, name)
            if re.fullmatch(r'bt_[0-9]+', name) and os.path.isdir(p) and not os.path.islink(p):
                shutil.move(p, os.path.join(archive, name))

    storage_cleanup.record_collation(args.workdir, collated, workers=io_workers)

    # --- step3 --case shard intermediates: delete outright ---
    # 2026-11-15 修正 (-sss 潜能增益): 只删已并入全局 HGTids.txt 的 per-case 碎片。
    # treedir.caseN/、.caseN/、From*.trees、*.info.txt、*.candidates.txt 是换 -cutoff
    # 重跑 step3 的保留集, 不再删除; .caseN/blastdir、.caseN/alignmentdir 由
    # step3 案例级清理 (cleanup_completed_steps/步骤完成钩子, -sss) 负责回收。
    removed = 0
    for name in os.listdir(args.workdir):
        match = re.fullmatch(r'HGTids\.case([1-9][0-9]*)\.txt', name)
        if (match and read_case_status(args.workdir, 3, int(match.group(1)))[0] == 'DONE'
                and os.path.isfile(os.path.join(args.workdir, '.merged.step3'))
                and os.path.isfile(os.path.join(args.workdir, 'HGT_final_info.txt'))):
            p = os.path.join(args.workdir, name)
            if os.path.isfile(p):
                os.remove(p)
                removed += 1

    print('[step4] collated run-time files -> per-species treedir/blastdir/alignmentdir + _run/ archive'
          + (', removed %d step3 case intermediates' % removed if removed else ''))

    # -sss step4 段 (增益计划第二步): groups/timeHGT 回收; --finalize 深度清理
    _sss_step4(args)


# ---------- step 5 ----------
def step5_visualization(args):
    try:
        """visualization — normalize clean deliverables -> figures + HTML report -> pack archives & purge caches."""
        import clean_deliverables
        clean_deliverables.prepare_clean_species_pre_vis(args)
        run([sys.executable, block('visualization'), '-dir', args.workdir, '--jobs', str(max(1,args.th*args.pj))])
        clean_deliverables.finalize_clean_species_post_vis(args)


    # ---------- cross-species split + result distribution (multiseqs / multigenomes) ----------
    except (SystemExit, Exception) as e:
        print(f"[WARN] step5_visualiza non-fatal skip ({e})", flush=True)

def read_fasta_entries(path):
    """Read a FASTA into [(header_id, sequence), ...]."""
    entries = []
    cur = None
    buf = []
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if cur is not None:
                    entries.append((cur, ''.join(buf)))
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur is not None:
            entries.append((cur, ''.join(buf)))
    return entries


def _parse_gff_location(gff_file, gff_type):
    """Use the same physical gene order as the final genomic-context filter."""
    data = read_merged_gene_locations(gff_file, gff_type)
    return (data['genechrom'], data['genelocationt'], data['genelocation'],
            {chrom: len(posmap) for chrom, posmap in data['genelocation'].items()})


def collect_flanking_gene_ids(args, target_hids, eligible=None, stop_on=None):
    """Collect flanking gene protein_ids (up/downstream of each target).

    singleseq / multiseqs only: whole-genome modes (singlegenome / multigenomes)
    never call this — they have no target/flanking distinction and mark every QID
    row TARGET. Reads the GFF to locate each target's neighbours on the same
    chrom, up to -fn on each side. Returns deduped flanking protein_ids (targets
    excluded). Empty when -fn<=0, no targets, or no GFF.
    """
    fn = getattr(args, 'flank_n', 1) or 0
    if fn <= 0 or not target_hids:
        return []
    gff_file = args.gff3 or args.gtf or args.gff
    if not gff_file or any(not os.path.isfile(p.strip()) for p in gff_file.split(',')):
        print('[step0] WARN: --flank-n %d but no GFF annotation; flanking genes skipped'
              % fn, file=sys.stderr)
        return []
    gff_type = 'gtf' if args.gtf else ('gff3' if args.gff3 else 'gff')
    locations = read_merged_gene_locations(gff_file, gff_type)
    return coding_flank_proteins(locations, target_hids, fn, eligible=eligible, stop_on=stop_on)


def select_multi_queries(args):
    """Select targets and physical flanks in their canonical global order."""
    pool = []  # (hid, seq, species_idx)
    for si, fl in enumerate(args.fls):
        entries = read_fasta_entries(fl)
        if not entries:
            print('[ERR] input FASTA empty: %s' % fl, file=sys.stderr)
            sys.exit(2)
        for hid, seq in entries:
            pool.append((hid, seq, si))
    if not pool:
        print('[ERR] no sequences in any -fl', file=sys.stderr)
        sys.exit(2)

    # Full proteome index (hid -> (seq, species_idx)) so flanking genes — which are
    # NOT in -target — can be pulled back by protein_id.
    full_pool = {hid: (seq, si) for hid, seq, si in pool}

    target_hids = []
    if getattr(args, 'target', None):
        want = resolve_names(args.target)
        if getattr(args, 'clust', None) == 'hog+revolutionhtl':
            requested = set(want)
            seen = set()
            for protein, _, _ in pool:
                if protein in requested:
                    if protein in seen:
                        raise ValueError('Ambiguous target protein ID in input FASTAs: ' + protein)
                    seen.add(protein)
            if len(requested) != len(want):
                raise ValueError('Duplicate target ID in -target')
        picked = []
        missing = []
        for t in want:
            hit = full_pool.get(t)
            if hit is not None:
                picked.append((t, hit[0], hit[1]))
            else:
                missing.append(t)
        if missing:
            print('[ERR] -target gene not found in any -fl pep: %s' % ','.join(missing),
                  file=sys.stderr)
            sys.exit(2)
        pool = picked
        target_hids = [x[0] for x in picked]

    # Flanking genes (multiseqs only; whole-genome multigenomes has no -target, so
    # target_hids is empty and this returns []). Each flanking gene is appended to
    # the pool with a FLANKING type so buildtree can stop at search-only for it.
    import protein_quality
    excluded_flanks = {}
    missing_flanks = {}
    def missing_flank(hid):
        if hid not in full_pool:
            missing_flanks[hid] = dict(id=hid, length_aa=None,
                                       reason='missing_from_input_fasta',
                                       role='MISSING_FLANK', counts_as_flank=None)
            return True
        return False
    def eligible_flank(hid):
        sequence, owner = full_pool[hid]
        why = protein_quality.reason(sequence)
        if why:
            excluded_flanks[hid] = protein_quality.record(hid, sequence, why, owner=owner,
                                                        role='EXCLUDED_FLANK', counts_as_flank=False)
            return False
        return True
    flanking_hids = (collect_flanking_gene_ids(args, target_hids, eligible=eligible_flank, stop_on=missing_flank)
                     if target_hids else [])
    if getattr(args, 'workdir', None):
        protein_quality.save(os.path.join(args.workdir, 'flank_quality_selection.json'),
            dict(policy=FLANK_LOCUS_POLICY, excluded=list(excluded_flanks.values()),
                 missing=list(missing_flanks.values()),
                 selected=flanking_hids, physical_loci_unchanged=True))
    gene_types = {hid: 'TARGET' for hid in target_hids}
    for fhid in flanking_hids:
        if fhid in full_pool and fhid not in gene_types:
            seq, si = full_pool[fhid]
            pool.append((fhid, seq, si))
            gene_types[fhid] = 'FLANKING'

    import protein_quality
    pool = protein_quality.filter_queries(pool, gene_types, getattr(args, 'workdir', None))
    kept = {row[0] for row in pool}
    target_hids = [h for h in target_hids if h in kept]
    if getattr(args, 'target', None) and not target_hids:
        raise ValueError('No target proteins remain after the40aa filter; see query_quality.json')
    gene_types = {h: role for h, role in gene_types.items() if h in kept}
    return pool, target_hids, gene_types


def step0_split_multi(args, tag='MULTI'):
    """Cross-species split (multiseqs/multigenomes): read every -fl species' whole
    proteome into ONE cross-species pool, write ONE shared Query_sequences_id.txt.

    multiseqs narrows the pool via -target; multigenomes passes no target → whole
    genome. Taxonomy is loaded ONCE (not per gene) — whole-genome N species would
    otherwise reload nodes.dmp/names.dmp for every gene.
    """
    fd = os.path.join(args.workdir, 'filesdir')
    os.makedirs(fd, exist_ok=True)

    if getattr(args, 'resume', False) and os.path.isfile(args.qid_file) and os.path.getsize(args.qid_file) > 0:
        if getattr(args, 'target', None):
            policy_file = os.path.join(args.workdir, '.hgtstart_step0.json')
            try:
                with open(policy_file) as f:
                    saved_policy = json.load(f).get('flank_locus_policy')
            except (OSError, ValueError):
                saved_policy = None
            if saved_policy != FLANK_LOCUS_POLICY:
                raise RuntimeError('Existing targeted Step0 pool uses an unverified flank-locus policy. '
                    'Preserve this workdir and its completed Step23; prepare the coding-neighbour '
                    'pool in a separate attempt instead of silently resuming Step0.')
        rows = read_qid(args.qid_file)
        if rows:
            args.target_resolved = rows[0][0]
            args.hid_species = qid_rows_hid_species(rows, fls=getattr(args, 'fls', None))
            print('[step0] SKIP split: %s already exists (%d seqs)' % (args.qid_file, len(rows)))
            return

    pool, target_hids, gene_types = select_multi_queries(args)

    taxdump = os.path.join(args.db, 'routinedatabase', 'taxdump')
    parent = rank = names = {}
    if taxdump and os.path.isdir(taxdump):
        parent, rank, names = load_taxonomy(taxdump)

    rows = []
    for idx, (hid, seq, si) in enumerate(pool):
        tid = args.ids[si]
        nid = 'n__%d@@%s' % (idx, tid)
        with open(os.path.join(fd, nid), 'w') as f:
            f.write('>%s %s\n%s\n' % (nid, hid, seq))
        if parent:
            lin = lineage_3term(str(tid), parent, rank, names)
            defn = '%s.%s@@%s' % (lin, hid, tid)
        else:
            defn = '%s@@%s' % (hid, tid)
        fl_base = os.path.abspath(args.fls[si])
        # col10 (index 9) = gene type: TARGET (default for whole-genome modes) or
        # FLANKING (singleseq/multiseqs neighbours). buildtree stops FLANKING rows
        # at search-only; downstream steps treat them as non-HGT query genes.
        gene_type = gene_types.get(hid, 'TARGET')
        rows.append([nid, defn, hid, fl_base,
                     hid, tag, 'NA', 'NA', 'NA', gene_type])

    write_qid(args.qid_file, rows)
    record_step0_flank_n(args, bool(target_hids))
    args.target_resolved = rows[0][0] if rows else ''
    # hid -> species stem map (qid col2=hid, col3=-fl path) for result distribution
    args.hid_species = qid_rows_hid_species(rows, fls=getattr(args, 'fls', None))
    print('[step0] split %d sequence(s) from %d species -> %s'
          % (len(rows), len(args.fls), args.qid_file))


def species_stems(args):
    """Result-folder stems for every -fl species (CORE is per-species; step4/step5 run inside each)."""
    return resolve_fl_stems(getattr(args, 'fls', None) or [])


def _is_multi_species_args(args):
    """True when args represents a multi-species caller context (multigenomes/multiseqs)."""
    if not getattr(args, 'fls', None):
        return False
    hid_map = getattr(args, 'hid_species', None)
    if hid_map is not None:
        return True
    return getattr(args, 'mode_tag', None) in ('multigenomes', 'multiseqs')


def _query_species_maps(args):
    """Build exact (nid, GeneName, Shortname) -> species_stem maps from Query_sequences_id.txt."""
    nid_to_species = {}
    long_to_species = {}
    short_to_all = {}
    qid_candidates = []
    if getattr(args, 'qid_file', None):
        qid_candidates.append(args.qid_file)
    if getattr(args, 'workdir', None):
        qid_candidates.append(os.path.join(args.workdir, 'Query_sequences_id.txt'))
    arg_fls = getattr(args, 'fls', None) or []
    pmap = fl_path_to_stem_map(arg_fls) if arg_fls else None
    seen_qids = set()
    for qpath in qid_candidates:
        if not qpath or qpath in seen_qids or not os.path.isfile(qpath):
            continue
        seen_qids.add(qpath)
        qrows = read_qid(qpath)
        distinct_r3 = list(dict.fromkeys(
            r[3] for r in qrows if len(r) >= 4 and r[3] and r[3] not in ('NA', 'N/A')
        ))
        eff_pmap = pmap if pmap is not None else fl_path_to_stem_map(distinct_r3)
        fmap = fl_path_to_stem_map(distinct_r3) if pmap is not None else {}
        for r in qrows:
            if len(r) < 4 or not r[3] or r[3] in ('NA', 'N/A'):
                continue
            stem = resolve_fl_path_stem(r[3], path_map=eff_pmap, fallback_map=fmap)
            nid_to_species[r[0]] = stem
            long_to_species[r[1]] = stem
            short_to_all.setdefault(r[2], []).append(stem)
        break
    short_to_species = dict(getattr(args, 'hid_species', None) or {})
    for hid, stems in short_to_all.items():
        uniq = list(dict.fromkeys(stems))
        if len(uniq) == 1:
            short_to_species[hid] = uniq[0]
        elif hid not in short_to_species:
            short_to_species[hid] = uniq[-1]
    return nid_to_species, long_to_species, short_to_species, {
        k: set(v) for k, v in short_to_all.items()
    }


def per_species_args(args, si, stem):
    """Single-species view of args for step4/step5 inside one species' result folder.

    step0-2 run merged across species; from step3 onward results live per species.
    Downstream blocks read that species' own HGTids/COREids/HGT_final_info from its
    <stem>_dir, with its own -gnm/-gff/-fl.
    """
    sp = copy.copy(args)
    sp.workdir = os.path.join(args.workdir, stem + '_dir')
    sp.is_species_deliverable_dir = True
    sp.case = 0
    sp.case_id = 0
    sp.fl = args.fls[si]
    sp.id = args.ids[si]
    sp.gnm = args.gnms[si] if args.gnms else (args.gnm or '')
    for f in ('gff3', 'gtf', 'gff'):
        setattr(sp, f, None)
    if args.gff_flag and args.gffs:
        setattr(sp, args.gff_flag, args.gffs[si])
    for attr in ('fls', 'ids', 'gnms', 'gffs', 'hid_species', 'species_stems'):
        if hasattr(sp, attr):
            setattr(sp, attr, None)
    return sp


def distribute_results(args):
    """Distribute cross-species run results into per-species <fl_stem>_dir.

    HOG/mmseqs clustering crosses species boundaries; run results live in the
    shared workdir; final results are distributed per species. Every input
    species in args.fls is guaranteed to receive its own <stem>_dir/HGT_final_info.txt
    with the exact global header (even when a species or the whole run retains 0 HGTs),
    plus any relative direction / EX-family / timeHGT evidence files referenced by its rows.
    """
    if not _is_multi_species_args(args):
        return
    all_stems = species_stems(args)
    if not all_stems:
        return
    stem_set = set(all_stems)
    for stem in all_stems:
        os.makedirs(os.path.join(args.workdir, stem + '_dir'), exist_ok=True)

    _, long_to_species, short_to_species, short_to_all = _query_species_maps(args)

    def _resolve_species(longname='', shortname=''):
        if longname:
            sp = long_to_species.get(longname)
            if sp in stem_set:
                return sp
        if shortname:
            sp = short_to_species.get(shortname)
            if sp in stem_set:
                return sp
        return None

    def _pick_species_by_short(lines, key_fn, retained_by_species=None):
        out = {s: [] for s in all_stems}
        for line in lines:
            hid = key_fn(line)
            owners = short_to_all.get(hid)
            if owners and len(owners) > 1 and retained_by_species is not None:
                matched = [s for s in all_stems if s in owners and hid in retained_by_species.get(s, ())]
                if matched:
                    for s in matched:
                        out[s].append(line)
                    continue
            s = _resolve_species(shortname=hid)
            if s in out:
                out[s].append(line)
        return out

    info_file = os.path.join(args.workdir, 'HGT_final_info.txt')
    info_header = None
    info_body = []
    info_by_species = {s: [] for s in all_stems}
    retained_shorts_by_species = {s: set() for s in all_stems}
    retained_longs_by_species = {s: set() for s in all_stems}
    if os.path.isfile(info_file):
        with open(info_file) as f:
            for line in f:
                line = line.rstrip('\n')
                if not line.strip():
                    continue
                if info_header is None and (line.startswith('#') or line.startswith('GeneName\t')):
                    info_header = line
                else:
                    info_body.append(line)

        columns = {c.lstrip('#'): i for i, c in enumerate((info_header or '').split('\t'))} if info_header else {}
        gene_idx = columns.get('GeneName', 0)
        short_idx = columns.get('Shortname', 1)
        copied_ex_dirs = set()

        for line in info_body:
            fields = line.split('\t')
            gname = fields[gene_idx] if len(fields) > gene_idx else ''
            sname = fields[short_idx] if len(fields) > short_idx else ''
            species = _resolve_species(longname=gname, shortname=sname)
            if species not in stem_set:
                continue
            info_by_species[species].append(line)
            if sname:
                retained_shorts_by_species[species].add(sname)
            if gname:
                retained_longs_by_species[species].add(gname)

            # Carry relative direction & EX family evidence files into <stem>_dir/
            for col in ('ReferenceTree', 'DirectionEvidence', 'GeneTreeSimplified', 'RootedTree', 'RootAlternatives'):
                i = columns.get(col)
                if i is None or i >= len(fields):
                    continue
                rel = fields[i]
                if not rel.startswith('HGT_direction/') or '..' in rel.split('/'):
                    continue
                src = os.path.join(args.workdir, rel)
                if os.path.isfile(src):
                    dst = os.path.join(args.workdir, species + '_dir', rel)
                    os.makedirs(os.path.dirname(dst), exist_ok=True)
                    shutil.copy2(src, dst)

            ex_root_src = os.path.join(args.workdir, 'ex_families')
            if os.path.isdir(ex_root_src) and species not in copied_ex_dirs:
                for sub_name in sorted(os.listdir(ex_root_src)):
                    if sub_name.startswith('.'):
                        continue
                    src_dir = os.path.join(ex_root_src, sub_name)
                    if os.path.isdir(src_dir):
                        dst_dir = os.path.join(args.workdir, species + '_dir', 'ex_families', sub_name)
                        os.makedirs(dst_dir, exist_ok=True)
                        for fn in os.listdir(src_dir):
                            sfp = os.path.join(src_dir, fn)
                            if os.path.isfile(sfp):
                                shutil.copy2(sfp, os.path.join(dst_dir, fn))
                copied_ex_dirs.add(species)

        for s in all_stems:
            ls = info_by_species[s]
            with open(os.path.join(args.workdir, s + '_dir', 'HGT_final_info.txt'), 'w') as o:
                if info_header:
                    o.write(info_header + '\n')
                for l in ls:
                    o.write(l + '\n')

    # Distribute side provenance tables when present (OGFamily_sources.tsv, metadata_evidence.json, timeHGT).
    og_sources = os.path.join(args.workdir, 'family_evidence', 'OGFamily_sources.tsv')
    if os.path.isfile(og_sources):
        with open(og_sources) as f:
            og_hdr = f.readline().rstrip('\n')
            og_rows = [l.rstrip('\n') for l in f if l.strip()]
        og_by_sp = {s: [] for s in all_stems}
        for row_line in og_rows:
            fld = row_line.split('\t')
            sp = _resolve_species(longname=fld[0] if fld else '', shortname=fld[1] if len(fld) > 1 else '')
            if sp in og_by_sp:
                og_by_sp[sp].append(row_line)
        for s, ls in og_by_sp.items():
            dst = os.path.join(args.workdir, s + '_dir', 'family_evidence', 'OGFamily_sources.tsv')
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            with open(dst, 'w') as o:
                if og_hdr:
                    o.write(og_hdr + '\n')
                for l in ls:
                    o.write(l + '\n')

    meta_ev = os.path.join(args.workdir, 'functional_annotation', 'metadata_evidence.json')
    if os.path.isfile(meta_ev):
        try:
            with open(meta_ev) as mf:
                meta_payload = json.load(mf)
            meta_rows = meta_payload.get('rows', [])
            meta_by_sp = {s: [] for s in all_stems}
            for item in meta_rows:
                sp = _resolve_species(longname=item.get('gene', ''))
                if sp in meta_by_sp:
                    meta_by_sp[sp].append(item)
            for s, items in meta_by_sp.items():
                dst = os.path.join(args.workdir, s + '_dir', 'functional_annotation', 'metadata_evidence.json')
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                sp_payload = dict(meta_payload, rows=items)
                with open(dst, 'w') as o:
                    json.dump(sp_payload, o, indent=2)
                    o.write('\n')
        except (OSError, ValueError):
            pass

    time_info = os.path.join(args.workdir, 'HGT_time_info.txt')
    if os.path.isfile(time_info):
        with open(time_info) as f:
            t_hdr = f.readline().rstrip('\n')
            t_rows = [l.rstrip('\n') for l in f if l.strip()]
        t_cols = {c.lstrip('#'): i for i, c in enumerate(t_hdr.split('\t'))} if t_hdr else {}
        t_by_sp = {s: [] for s in all_stems}
        for row_line in t_rows:
            fld = row_line.split('\t')
            sp = _resolve_species(
                longname=fld[t_cols.get('GeneName', 0)] if len(fld) > t_cols.get('GeneName', 0) else '',
                shortname=fld[t_cols.get('Shortname', 1)] if len(fld) > t_cols.get('Shortname', 1) else '',
            )
            if sp not in t_by_sp:
                continue
            t_by_sp[sp].append(row_line)
            ev_i = t_cols.get('EvidencePath')
            if ev_i is not None and ev_i < len(fld):
                rel_tp = fld[ev_i]
                parts = rel_tp.split('/')
                if len(parts) >= 3 and parts[0] == 'timeHGT' and '..' not in parts:
                    tp_dir = os.path.join('timeHGT', parts[1])
                    src_tp = os.path.join(args.workdir, tp_dir)
                    if os.path.isdir(src_tp):
                        dst_tp = os.path.join(args.workdir, sp + '_dir', tp_dir)
                        os.makedirs(dst_tp, exist_ok=True)
                        for fn in os.listdir(src_tp):
                            sfp = os.path.join(src_tp, fn)
                            if os.path.isfile(sfp):
                                shutil.copy2(sfp, os.path.join(dst_tp, fn))
        for s, ls in t_by_sp.items():
            with open(os.path.join(args.workdir, s + '_dir', 'HGT_time_info.txt'), 'w') as o:
                if t_hdr:
                    o.write(t_hdr + '\n')
                for l in ls:
                    o.write(l + '\n')

    hgt_file = os.path.join(args.workdir, 'HGTids.txt')
    if os.path.isfile(hgt_file):
        with open(hgt_file) as f:
            lines = [l.rstrip('\n') for l in f if l.strip()]
        picked = _pick_species_by_short(
            lines, lambda l: l,
            retained_by_species=retained_shorts_by_species if os.path.isfile(info_file) else None,
        )
        for s, ls in picked.items():
            with open(os.path.join(args.workdir, s + '_dir', 'HGTids.txt'), 'w') as o:
                o.write('\n'.join(ls) + ('\n' if ls else ''))

    # HGT_events.txt: one representative hid per line (dedup_hgt_events output).
    events_file = os.path.join(args.workdir, 'HGT_events.txt')
    if os.path.isfile(events_file):
        with open(events_file) as ef:
            lines = [l.rstrip('\n') for l in ef if l.strip()]
        picked = _pick_species_by_short(
            lines, lambda l: l,
            retained_by_species=retained_shorts_by_species if os.path.isfile(info_file) else None,
        )
        for s, ls in picked.items():
            with open(os.path.join(args.workdir, s + '_dir', 'HGT_events.txt'), 'w') as o:
                o.write('\n'.join(ls) + ('\n' if ls else ''))

    # HGT_filtered__flanking_info: header + one hid per line (col1 = gene).
    flank_file = os.path.join(args.workdir, 'HGT_filtered__flanking_info')
    if os.path.isfile(flank_file):
        flank_header = None
        flank_body = []
        with open(flank_file) as f:
            for line in f:
                line = line.rstrip('\n')
                if not line.strip():
                    continue
                if flank_header is None:
                    flank_header = line
                else:
                    flank_body.append(line)

        def _flank_hid(line):
            fld = line.split('\t')
            return fld[0] if fld else ''

        picked = _pick_species_by_short(
            flank_body, _flank_hid,
            retained_by_species=retained_shorts_by_species if os.path.isfile(info_file) else None,
        )
        for s, ls in picked.items():
            with open(os.path.join(args.workdir, s + '_dir', 'HGT_filtered__flanking_info'), 'w') as o:
                if flank_header:
                    o.write(flank_header + '\n')
                for l in ls:
                    o.write(l + '\n')

    # Preserve exclusion reasons alongside each species' retained HGT results.
    context_file = os.path.join(args.workdir, 'HGT_context_filter.tsv')
    if os.path.isfile(context_file):
        with open(context_file) as stream:
            context_header = stream.readline().rstrip('\n')
            context_rows = [line.rstrip('\n') for line in stream if line.strip()]
        columns = context_header.split('\t')
        annot_idx = columns.index('annotation') if 'annotation' in columns else None
        gff_to_species = {}
        if getattr(args, 'gffs', None) and len(args.gffs) == len(all_stems):
            for gff_p, stem in zip(args.gffs, all_stems):
                gff_to_species[os.path.realpath(gff_p)] = stem
                gff_to_species[gff_p] = stem
        clear_old_flanks = False
        if not os.path.isfile(flank_file) and 'status' in columns and 'reasons' in columns:
            status_idx, reasons_idx = columns.index('status'), columns.index('reasons')
            fields = [line.split('\t') for line in context_rows]
            clear_old_flanks = bool(fields) and all(
                len(row) > max(status_idx, reasons_idx)
                and row[status_idx] == 'not_applied' and row[reasons_idx] == 'nofilter'
                for row in fields)
            if not fields and os.path.isfile(info_file):
                with open(info_file) as stream:
                    clear_old_flanks = not any(line.strip() and not line.startswith('#')
                                               for line in stream)
        ctx_by_sp = {s: [] for s in all_stems}
        for row_line in context_rows:
            fld = row_line.split('\t')
            sp = None
            if annot_idx is not None and annot_idx < len(fld) and fld[annot_idx] not in ('', 'NA'):
                sp = gff_to_species.get(fld[annot_idx]) or gff_to_species.get(os.path.realpath(fld[annot_idx]))
            if sp not in stem_set:
                sp = _resolve_species(shortname=fld[0] if fld else '')
            if sp in ctx_by_sp:
                ctx_by_sp[sp].append(row_line)
        for species, lines in ctx_by_sp.items():
            with open(os.path.join(args.workdir, species + '_dir', 'HGT_context_filter.tsv'), 'w') as out:
                out.write(context_header + '\n')
                out.writelines(line + '\n' for line in lines)
            if clear_old_flanks:
                for name in ('HGT_filtered__flanking_info', 'HGT_filtered__flanking_info.svg'):
                    try:
                        os.remove(os.path.join(args.workdir, species + '_dir', name))
                    except FileNotFoundError:
                        pass

    # COREids.txt: step0 coregene writes single-species CORE to the shared workdir;
    # copy to each species' _dir so per-species step4 finds it. Multi-species
    # step0_coregene writes each _dir directly; if pre-disambiguation Step 0 collided
    # basename stems (e.g. multiple .../GCF_xxx/proteins.faa -> proteins_dir/COREids.txt),
    # recover each species' exact BUSCO core_ids.txt from coregene/species_%02d/core_ids.txt.
    core_file = os.path.join(args.workdir, 'COREids.txt')
    if len(all_stems) == 1 and os.path.isfile(core_file):
        for stem in all_stems:
            shutil.copy(core_file, os.path.join(args.workdir, stem + '_dir', 'COREids.txt'))
    elif len(all_stems) > 1:
        parent_prep_cg = os.path.join(os.path.dirname(os.path.abspath(args.workdir)), 'prepared', 'coregene')
        for si, stem in enumerate(all_stems):
            sp_core_dst = os.path.join(args.workdir, stem + '_dir', 'COREids.txt')
            if os.path.isfile(sp_core_dst) and os.path.getsize(sp_core_dst) > 0:
                continue
            for cg_root in (os.path.join(args.workdir, 'coregene'), parent_prep_cg):
                idx_core = os.path.join(cg_root, 'species_%02d' % si, 'core_ids.txt')
                if os.path.isfile(idx_core) and os.path.getsize(idx_core) > 0:
                    os.makedirs(os.path.dirname(sp_core_dst), exist_ok=True)
                    shutil.copy2(idx_core, sp_core_dst)
                    break

    print('[%s] results distributed to %d species folder(s): %s'
          % (getattr(args, 'mode_tag', 'multi'), len(all_stems),
             ', '.join(s + '_dir' for s in all_stems)))
