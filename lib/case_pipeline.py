#!/usr/bin/env python3
"""Generate and supervise staged case runs. Generation never runs computation.

The generated shell entry point calls this module on the submission host. Each
LSF job runs a receipt-writing wrapper on a compute node; only that wrapper runs
hgtstart. No worker waits for siblings while occupying a compute slot.
"""
import argparse
import datetime
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time
import uuid

ROOT = Path(__file__).resolve().parents[1]


def selected_steps(value):
    if value == 'all':
        return list(range(6))
    tokens = value.replace(',', ' ').split()
    if not tokens or any(not t.isdigit() or any(c not in '012345' for c in t)
                         for t in tokens):
        raise ValueError('invalid -step: %s' % value)
    return sorted({int(c) for t in tokens for c in t})


def phases(value):
    """Create separate stages for steps 2 and 3 so each can be scheduled independently."""
    return [str(step) for step in selected_steps(value)]


def requested(argv):
    """Lightweight dispatcher check, before taxonomy/input normalization writes."""
    opts = {'step': 'all', 'case': '0', 'case-id': '0'}
    i = 0
    while i < len(argv):
        key, equal, value = argv[i].lstrip('-').partition('=')
        if argv[i].startswith('-') and key in opts:
            if not equal:
                i += 1
                value = argv[i] if i < len(argv) else ''
            opts[key] = value
        i += 1
    try:
        return (int(opts['case']) > 0 and int(opts['case-id']) == 0
                and len(phases(opts['step'])) > 1)
    except ValueError:
        return False  # the caller's parser reports malformed options


def auto_cores():
    """Resolve per-node resources from the scheduler allocation or local CPU count at runtime."""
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

def fingerprint(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()




def make_plan(args, mode, argv, root=ROOT):
    default = (os.path.splitext(os.path.basename(args.fl))[0] + '_dir'
               if mode == 'singlegenome' else mode + '_work')
    workdir = os.path.abspath(args.workdir or default)
    # Keep all biological options verbatim, including comma-separated paths.
    # Execution always chdirs to the generation directory, preserving relative paths.
    base = []
    i = 0
    while i < len(argv):
        a = argv[i]
        key = a.split('=', 1)[0].lstrip('-')
        if a.startswith('-') and key in ('step', 'case', 'case-id', 'workdir', 'mode'):
            i += 1 if '=' in a else 2
            continue
        base.append(a)
        i += 1
    slots = max(1, args.th) * max(1, args.pj)
    case_n = int(getattr(args, 'case', 0) or 0)
    plan = {'version': 1, 'mode': mode, 'cwd': os.getcwd(), 'workdir': workdir,
            'case_n': case_n, 'slots': slots, 'python': sys.executable,
            'runner': str(root / 'lib/case_pipeline.py'), 'phases': []}
    prefix = [sys.executable, str(root / 'hgtstart'), '-mode', mode] + base
    for phase in phases(args.step):
        sharded = phase in ('1', '2', '3', '23')
        command = prefix + ['--workdir', workdir, '--step', phase,
                            '--case', str(case_n if sharded else 0)]
        plan['phases'].append({'step': phase, 'count': case_n if sharded else 1,
                               'sharded': sharded, 'command': command})
    return plan


def maybe_generate(args, mode, argv):
    if not requested(argv):
        return False
    if args.th < 1 or args.pj < 1:
        raise ValueError('-th and -pj must be positive')
    plan = make_plan(args, mode, argv)
    print('#!/bin/sh')
    print('# Generated HGTstart pipeline: %s; %d cases. Generation runs no jobs.'
          % (' -> '.join(p['step'] for p in plan['phases']), args.case))
    print('# Run this file with bash. Internal process executor; no cluster scheduler required.')
    print('# Options: --max-slots N --jobs N (explicit local CPU/worker budgets)')
    print('# Re-running reattaches submitted jobs; --retry-failed retries terminal failures.')
    print('exec %s %s --plan-stdin "$@" <<\'HGTSTART_CASE_PLAN\'' %
          (shlex.quote(plan['python']), shlex.quote(plan['runner'])))
    print(json.dumps(plan, indent=2, sort_keys=True))
    print('HGTSTART_CASE_PLAN')
    print('[case pipeline] Generated stages %s. Run the saved script to start; '
          'nothing has been submitted or computed.' %
          ' -> '.join(p['step'] for p in plan['phases']), file=sys.stderr)
    return True


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def save(path, data):
    path = Path(path)
    temp = path.with_name(path.name + '.tmp.' + uuid.uuid4().hex)
    try:
        with temp.open('x') as out:
            json.dump(data, out, sort_keys=True, indent=2)
            out.write('\n')
            out.flush()
            os.fsync(out.fileno())
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


def load(path):
    return json.loads(Path(path).read_text())


def marker_stamp(path):
    try:
        s = path.stat()
        return (s.st_ino, s.st_mtime_ns, s.st_size)
    except FileNotFoundError:
        return None


def worker(job):
    """Called inside a job, never during generation. Receipt belongs to one attempt."""
    result = {'token': job['token'], 'command': job['command'], 'started': now(),
              'host': os.uname().nodename, 'pid': os.getpid(), 'status': 'FAILED'}
    markers = [Path(p) for p in job['markers']]
    before = [marker_stamp(p) for p in markers]
    # Some shared filesystems expose whole-second mtimes. A same-second
    # retry can rewrite DONE in place without changing the stamp. Start
    # the writer in a later tick and still require a new stamp below.
    second = 1_000_000_000
    now_ns = time.time_ns()
    if any(old and old[1] % second == 0 and abs(now_ns - old[1]) < 2 * second
           for old in before):
        time.sleep(1.05)
    try:
        if job.get('cpu_affinity') is not None and hasattr(os, 'sched_setaffinity'):
            os.sched_setaffinity(0, job['cpu_affinity'])
        result['cpu_affinity'] = sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None
        result['cpu_slots'] = job.get('cpu_slots')
        code = subprocess.call(job['command'], cwd=job['cwd'], env=dict(os.environ, **job.get('environment',{})))
        result['returncode'] = code
        if code:
            raise RuntimeError('hgtstart exited with status %d' % code)
        for p, old in zip(markers, before):
            if marker_stamp(p) == old or not p.is_file():
                raise RuntimeError('no fresh completion record: %s' % p)
            if p.read_text().splitlines()[:1] != ['DONE']:
                raise RuntimeError('completion record is not DONE: %s' % p)
        result['status'] = 'DONE'
    except BaseException as exc:
        result['error'] = '%s: %s' % (type(exc).__name__, exc)
    result['finished'] = now()
    save(job['receipt'], result)
    return 0 if result['status'] == 'DONE' else 1


class PipelineError(RuntimeError):
    pass


class Supervisor:
    def __init__(self, plan, executor='local', queue=None, jobs=None,
                 max_slots=None, poll_seconds=.2, retry_failed=False):
        if executor != 'local':
            raise PipelineError('HGTstart runs cases internally; external scheduler executors are not supported')
        if max_slots is None:
            max_slots = plan['slots'] * (jobs or 1)
        self.plan = plan
        self.executor = executor
        self.queue = queue
        self.limit = min(plan['case_n'], jobs or plan['case_n'], max_slots // plan['slots'])
        if self.limit < 1:
            raise PipelineError('worker needs %d slots, exceeding --max-slots %d'
                                % (plan['slots'], max_slots))
        self.poll_seconds = poll_seconds
        self.retry_failed = retry_failed
        self.ident = fingerprint(plan)
        self.root = Path(plan['workdir']) / '.case_pipeline'
        self.folder = self.root / self.ident[:20]
        self.state_file = self.folder / 'state.json'
        self.processes = {}
        self.cpu_pool = sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None
        available = len(self.cpu_pool) if self.cpu_pool is not None else (os.cpu_count() or 1)
        if max_slots > available:
            raise PipelineError('Explicit local CPU budget exceeds available CPUs')

    def persist(self):
        self.state['updated'] = now()
        save(self.state_file, self.state)

    def receipt_ok(self, task):
        path = Path(task['job']['receipt'])
        if not path.is_file():
            return False
        data = load(path)
        return (data.get('token') == task['job']['token']
                and data.get('command') == task['job']['command']
                and data.get('status') == 'DONE' and data.get('returncode') == 0)

    def prepare(self, phase, cid):
        label = 'step%s.%s' % (phase['step'], 'case%d' % cid if phase['sharded'] else 'all')
        token = uuid.uuid4().hex
        command = list(phase['command'])
        if phase['sharded']:
            command += ['--case-id', str(cid)]
        markers = ([str(Path(self.plan['workdir']) / '.progress' / ('step' + s) / ('case%d' % cid))
                    for s in phase['step']] if phase['sharded'] else [])
        job = {'token': token, 'command': command, 'cwd': self.plan['cwd'],
               'markers': markers, 'receipt': str(self.folder / (label + '.' + token + '.json'))}
        if phase['step']=='4' and not phase['sharded'] and self.plan.get('flanking_cases'):
            config=dict(self.plan['flanking_cases'],retry_failed=self.retry_failed)
            job['environment']={'HGTSTART_FLANK_CASES':json.dumps(config,sort_keys=True)}
        spec = self.folder / (label + '.' + token + '.job.json')
        save(spec, job)
        return {'label': label, 'state': 'NEW', 'job': job, 'spec': str(spec),
                'stdout': str(spec) + '.out', 'stderr': str(spec) + '.err'}

    def submit(self, task):
        if task['state'] != 'NEW':
            raise PipelineError('Unconfirmed previous process launch; inspect PID and receipt')
        # Allocate disjoint Linux CPU sets; children inherit affinity. On Mac,
        # explicit tool thread limits and worker count enforce the same budget.
        if self.cpu_pool is not None:
            used = set(cpu for tasks in self.state['tasks'].values() for t in tasks
                       if t['state'] == 'SUBMITTED' for cpu in t['job'].get('cpu_affinity', []))
            free = [cpu for cpu in self.cpu_pool if cpu not in used]
            if len(free) < self.plan['slots']:
                raise PipelineError('No unassigned local CPU slots')
            task['job']['cpu_affinity'] = free[-self.plan['slots']:]
        task['job']['cpu_slots'] = self.plan['slots']
        save(task['spec'], task['job'])
        task['state'] = 'SUBMITTING'
        self.persist()
        command = [self.plan['python'], self.plan['runner'], '--worker', task['spec']]
        with open(task['stdout'], 'ab') as out, open(task['stderr'], 'ab') as err:
            proc = subprocess.Popen(command, cwd=self.plan['cwd'], stdout=out, stderr=err)
        task['pid'] = proc.pid
        self.processes[task['job']['token']] = proc
        task['state'] = 'SUBMITTED'
        self.persist()

    def poll(self, tasks):
        for task in tasks:
            proc = self.processes.get(task['job']['token'])
            if proc is None:
                receipt = Path(task['job']['receipt'])
                if receipt.is_file():
                    record = load(receipt)
                    if (record.get('token') == task['job']['token']
                            and record.get('command') == task['job']['command']):
                        task['state'] = 'DONE' if self.receipt_ok(task) else 'FAILED'
                        continue
                raise PipelineError('Worker cannot be reattached; inspect PID %s and receipt without restarting it.'
                                    % task.get('pid'))
            code = proc.poll()
            if code is not None:
                task['state'] = 'DONE' if code == 0 and self.receipt_ok(task) else 'FAILED'
                task['process_exit'] = code
                if task['state'] == 'FAILED':
                    task['error'] = 'Nonzero process exit or missing matching completion receipt'
        self.persist()

    def run_phase(self, phase):
        key = phase['step']
        tasks = self.state['tasks'].get(key)
        if tasks is None:
            if phase['sharded']:
                # Old records outside this plan must not contaminate the legacy
                # cross-event gate, which counts case files. Preserve them and stop.
                for step in key:
                    folder = Path(self.plan['workdir']) / '.progress' / ('step' + step)
                    for path in folder.glob('case*'):
                        m = re.fullmatch(r'case([1-9][0-9]*)', path.name)
                        if m and int(m.group(1)) > phase['count']:
                            raise PipelineError('Existing case count conflicts with this plan: %s' % path)
            tasks = [self.prepare(phase, cid) for cid in range(1, phase['count'] + 1)]
            self.state['tasks'][key] = tasks
            self.persist()
        active = [t for t in tasks if t['state'] == 'SUBMITTED']
        if active:
            # Discover any jobs that finished while the controller was stopped
            # before deciding which terminal failures --retry-failed may retry.
            self.poll(active)
        for i, task in enumerate(tasks):
            if task['state'] == 'DONE' and not self.receipt_ok(task):
                raise PipelineError('Saved completion receipt missing or changed: ' + task['label'])
            if task['state'] in ('SUBMITTING', 'UNKNOWN_SUBMISSION'):
                raise PipelineError('Unconfirmed previous submission: ' + task['label'])
            if task['state'] == 'FAILED' and self.retry_failed:
                replacement = self.prepare(phase, i + 1)
                replacement['previous_attempts'] = task.get('previous_attempts', []) + [
                    {k: v for k, v in task.items() if k != 'previous_attempts'}]
                tasks[i] = replacement
        self.persist()
        while True:
            failed = [t for t in tasks if t['state'] == 'FAILED']
            active = [t for t in tasks if t['state'] == 'SUBMITTED']
            if failed:
                raise PipelineError('Stage %s failed: %s. Later stages were not started. '
                                    'Fix the cause, then rerun with --retry-failed. Active jobs: %s'
                                    % (key, ', '.join(t['label'] for t in failed),
                                       ', '.join(str(t.get('job_id', t.get('pid'))) for t in active) or 'none'))
            if all(t['state'] == 'DONE' for t in tasks):
                print('[case pipeline] step%s: all %d workers verified DONE' % (key, len(tasks)), flush=True)
                return
            for task in tasks:
                if len(active) >= self.limit:
                    break
                if task['state'] == 'NEW':
                    self.submit(task)
                    active.append(task)
            self.poll(active)
            if any(t['state'] == 'SUBMITTED' for t in tasks):
                time.sleep(self.poll_seconds)

    def run(self):
        self.folder.mkdir(parents=True, exist_ok=True)
        # One supervisor per workdir, including different generated plans.
        with (self.root / 'controller.lock').open('a+') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise PipelineError('A pipeline supervisor already owns this workdir.')
            if self.state_file.exists():
                self.state = load(self.state_file)
                if self.state['plan_sha256'] != self.ident or self.state['executor'] != self.executor:
                    raise PipelineError('Plan/executor differs from the recorded run.')
            else:
                # A different unfinished plan may still own jobs after its
                # controller stopped. Never create overlapping workdir writers.
                for state_file in self.root.glob('*/state.json'):
                    other = load(state_file)
                    if other.get('status') != 'DONE':
                        raise PipelineError('Another unfinished plan exists: %s' % state_file)
                self.state = {'version': 1, 'plan_sha256': self.ident, 'plan': self.plan,
                              'executor': self.executor, 'created': now(), 'tasks': {}}
            self.state['status'] = 'RUNNING'
            self.persist()
            try:
                for phase in self.plan['phases']:
                    self.run_phase(phase)
                self.state['status'] = 'DONE'
            except BaseException as exc:
                self.state['status'] = 'STOPPED'
                self.state['error'] = '%s: %s' % (type(exc).__name__, exc)
                raise
            finally:
                self.persist()


def positive(value):
    result = int(value)
    if result < 1:
        raise argparse.ArgumentTypeError('must be positive')
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    select = parser.add_mutually_exclusive_group(required=True)
    select.add_argument('--plan-stdin', action='store_true', help='read the generated JSON plan from stdin')
    select.add_argument('--worker', help=argparse.SUPPRESS)
    parser.add_argument('--executor', choices=['local'], default='local', help='internal process workers (default)')
    parser.add_argument('--max-slots', type=int, default=-1,
                        help='explicit local CPU budget, integer >=1 (default 1)')
    parser.add_argument('--jobs', type=positive, help='maximum simultaneous case workers')
    parser.add_argument('--poll-seconds', type=positive, default=10)
    parser.add_argument('--retry-failed', action='store_true')
    args = parser.parse_args(argv)
    if args.max_slots <= 0:
        args.max_slots = auto_cores()  # Resolve node capacity at execution time.
    if args.worker:
        return worker(load(args.worker))
    try:
        plan = json.load(sys.stdin)
        Supervisor(plan, executor=args.executor, jobs=args.jobs,
                   max_slots=args.max_slots, poll_seconds=args.poll_seconds,
                   retry_failed=args.retry_failed).run()
        return 0
    except (PipelineError, OSError, ValueError) as exc:
        print('[ERR] case pipeline: ' + str(exc), file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print('[case pipeline] Supervisor stopped. Started worker processes were not cancelled; '
              'inspect process receipts before resuming.', file=sys.stderr)
        return 130


if __name__ == '__main__':
    sys.exit(main())
