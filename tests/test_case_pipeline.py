"""Local supervisor/worker integration tests; no biological tools or real LSF."""
import contextlib
import io
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
import case_pipeline as cp


STUB = '''import json,sys,time
from pathlib import Path
args=sys.argv[1:]
def opt(n, default=None):
    return args[args.index(n)+1] if n in args else default
w=Path(opt('--workdir'));w.mkdir(parents=True,exist_ok=True)
s=opt('--step');c=opt('--case-id','0'); label=s+':'+c
with (w/'events').open('a') as f: f.write('start '+label+'\\n')
time.sleep(0.04 if c=='1' else 0.01)
for step in s:
    if step in '123' and c!='0':
        p=w/'.progress'/('step'+step)/('case'+c);p.parent.mkdir(parents=True,exist_ok=True)
        p.write_text('DONE\\n')
with (w/'events').open('a') as f: f.write('end '+label+'\\n')
if (w/('fail-'+label)).exists(): sys.exit(7)
'''


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='hgt case $ ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.work = self.root / "work ' space"
        self.stub = self.root / 'stub worker.py'
        self.stub.write_text(STUB)

    def plan(self, steps='123', count=3, slots=1):
        args = SimpleNamespace(fl='missing.faa', workdir=str(self.work),
                               th=slots, pj=1, case=count, step=steps)
        plan = cp.make_plan(args, 'multiseqs', ['--step', steps, '--case', str(count)])
        for phase in plan['phases']:
            cmd = phase['command']
            phase['command'] = [sys.executable, str(self.stub)] + cmd[4:]
        return plan

    def execute(self, plan, **kw):
        sup = cp.Supervisor(plan, executor='local', jobs=3, max_slots=3,
                            poll_seconds=0.01, **kw)
        with contextlib.redirect_stdout(io.StringIO()):
            sup.run()
        return sup

    def test_all_barriers_and_each_global_stage_once(self):
        sup = self.execute(self.plan('all'))
        self.assertEqual(sup.state['status'], 'DONE')
        events = (self.work / 'events').read_text().splitlines()
        for stage in ['0', '4', '5']:
            self.assertEqual(events.count('start '+stage+':0'), 1)
        self.assertLess(events.index('end 0:0'), events.index('start 1:1'))
        for a, b in [('1', '2'), ('2', '3'), ('3', '4')]:
            finishes = [i for i, e in enumerate(events) if e.startswith('end '+a+':')]
            starts = [i for i, e in enumerate(events) if e.startswith('start '+b+':')]
            self.assertLess(max(finishes), min(starts))
        self.assertLess(events.index('end 4:0'), events.index('start 5:0'))

    def test_failed_case_blocks_next_stage_and_retry_skips_successes(self):
        self.work.mkdir()
        failure = self.work / 'fail-1:2'
        failure.touch()
        plan = self.plan()
        sup = cp.Supervisor(plan, executor='local', jobs=3, max_slots=3, poll_seconds=0.01)
        with self.assertRaisesRegex(cp.PipelineError, 'Stage 1 failed'):
            sup.run()
        self.assertNotIn('start 2:', (self.work/'events').read_text())
        # Wait for any local siblings before making assertions about retry.
        for proc in sup.processes.values():
            proc.wait(timeout=10)
        failure.unlink()
        self.execute(plan, retry_failed=True)
        events = (self.work/'events').read_text()
        self.assertEqual(events.count('start 1:2\n'), 2)
        self.assertEqual(events.count('start 1:1\n'), 1)
        self.assertEqual(events.count('start 1:3\n'), 1)
        before = events
        self.execute(plan)
        self.assertEqual((self.work/'events').read_text(), before)

    def test_global_step_failure_stops_all(self):
        self.work.mkdir(); (self.work/'fail-0:0').touch()
        with self.assertRaises(cp.PipelineError):
            self.execute(self.plan('all'))
        self.assertNotIn('start 1:', (self.work/'events').read_text())

    def test_stale_done_markers_cannot_count_as_success(self):
        marker = self.work/'.progress/step1/case1'
        marker.parent.mkdir(parents=True); marker.write_text('DONE\n')
        job = {'token': 'new-token', 'command': [sys.executable, '-c', 'pass'],
               'cwd': str(self.root), 'markers': [str(marker)],
               'receipt': str(self.root/'receipt.json')}
        self.assertEqual(cp.worker(job), 1)
        self.assertIn('no fresh', cp.load(job['receipt'])['error'])

    def test_worker_requires_every_declared_marker_fresh(self):
        # 拆分前 '23' 单 phase 会同时声明 step2+step3 两枚完成标记; 拆分后每 phase
        # 只声明一枚, 但 worker 的"所有声明标记都必须本次新写"契约必须保持。
        marker = self.work/'.progress/step2/case1'
        marker.parent.mkdir(parents=True); marker.write_text('DONE\n')  # 旧标记 (不新鲜)
        other = self.work/'.progress/step3/case1'
        other.parent.mkdir(parents=True)
        job = {'token': 'new-token', 'command': [sys.executable, '-c', 'pass'],
               'cwd': str(self.root), 'markers': [str(marker), str(other)],
               'receipt': str(self.root/'receipt.json')}
        self.assertEqual(cp.worker(job), 1)
        self.assertIn('no fresh', cp.load(job['receipt'])['error'])

    def test_split_phases_after_step23_separation(self):
        self.assertEqual(cp.phases('0123'), ['0', '1', '2', '3'])
        self.assertEqual(cp.phases('012345'), ['0', '1', '2', '3', '4', '5'])
        self.assertEqual(cp.phases('all'), ['0', '1', '2', '3', '4', '5'])
        self.assertEqual(cp.phases('23'), ['2', '3'])
        self.assertEqual(cp.phases('02345'), ['0', '2', '3', '4', '5'])
        plan = self.plan('0123', count=3)
        self.assertEqual([p['step'] for p in plan['phases']], ['0', '1', '2', '3'])

    def test_nonzero_exit_cannot_be_hidden_by_done_marker(self):
        self.work.mkdir(); (self.work/'fail-1:1').touch()
        plan = self.plan(); sup = cp.Supervisor(plan);sup.folder.mkdir(parents=True)
        task = sup.prepare(plan['phases'][0], 1)
        self.assertEqual(cp.worker(task['job']), 1)
        self.assertEqual(cp.load(task['job']['receipt'])['returncode'], 7)

    def test_resources_and_conflicting_case_records(self):
        with self.assertRaisesRegex(cp.PipelineError, 'exceeding'):
            cp.Supervisor(self.plan(slots=8), max_slots=4)
        sup = cp.Supervisor(self.plan(slots=4), max_slots=8, jobs=7)
        self.assertEqual(sup.limit, 2)
        path = self.work/'.progress/step1/case9'
        path.parent.mkdir(parents=True);path.write_text('DONE\n')
        with self.assertRaisesRegex(cp.PipelineError, 'conflicts'):
            self.execute(self.plan())





    def test_external_executors_are_rejected(self):
        for engine in ('lsf', 'slurm'):
            with self.assertRaisesRegex(cp.PipelineError, 'internally'):
                cp.Supervisor(self.plan(), executor=engine)

    def test_ambiguous_process_launch_is_not_replayed(self):
        plan=self.plan();sup=cp.Supervisor(plan,jobs=1)
        with patch.object(cp.subprocess,'Popen',side_effect=OSError('launch lost')) as launch:
            with self.assertRaises(OSError):sup.run()
            self.assertEqual(launch.call_count,1)
            with self.assertRaisesRegex(cp.PipelineError,'Unconfirmed'):
                cp.Supervisor(plan,jobs=1).run()
            self.assertEqual(launch.call_count,1)

    def test_internal_engine_never_invokes_scheduler(self):
        # Actual subprocess workers on Linux/Mac, with scheduler variables unset.
        with patch.dict(os.environ, {'PATH':'/usr/bin:/bin'}, clear=False), patch.object(cp.subprocess,'run',side_effect=AssertionError('No scheduler calls')):
            sup=self.execute(self.plan('all',count=2))
        self.assertEqual(sup.state['status'],'DONE')
        if hasattr(os,'sched_getaffinity'):
            for tasks in sup.state['tasks'].values():
                for task in tasks:
                    self.assertEqual(len(cp.load(task['job']['receipt'])['cpu_affinity']),1)

    def test_existing_single_phase_and_case_workers_not_intercepted(self):
        for argv in [['-case','3','-step','1'],
                     ['-case','0','-step','all'],['-case','3','-case-id','1','-step','123']]:
            self.assertFalse(cp.requested(argv))
        # step23 拆分后 (2026-11-15): -step 23 是两个 stage, 属于生成请求.
        self.assertTrue(cp.requested(['-case','3','-step','23']))
        self.assertTrue(cp.requested(['--case=3']))  # implicit all

    def test_generated_shell_runs_local_stubs_from_a_different_cwd(self):
        plan = self.plan(count=2)
        out = io.StringIO()
        args = SimpleNamespace(case=2,th=1,pj=1,step='123')
        with patch.object(cp,'make_plan',return_value=plan), contextlib.redirect_stdout(out), \
                contextlib.redirect_stderr(io.StringIO()):
            self.assertTrue(cp.maybe_generate(args,'multiseqs',['-case','2','-step','123']))
        script = self.root/'entry point.sh';script.write_text(out.getvalue())
        result = subprocess.run(['bash',str(script),'--executor','local','--jobs','2',
                                 '--max-slots','2','--poll-seconds','1'],
                                cwd=self.root,capture_output=True,text=True,timeout=30)
        self.assertEqual(result.returncode,0,result.stderr)
        state=cp.load(self.work/'.case_pipeline'/cp.fingerprint(plan)[:20]/'state.json')
        self.assertEqual(state['status'],'DONE')

    def test_concurrent_supervisor_and_other_unfinished_plan_are_blocked(self):
        plan=self.plan();sup=cp.Supervisor(plan);sup.folder.mkdir(parents=True)
        with (sup.root/'controller.lock').open('a+') as lock:
            cp.fcntl.flock(lock,cp.fcntl.LOCK_EX | cp.fcntl.LOCK_NB)
            with self.assertRaisesRegex(cp.PipelineError,'already owns'):
                sup.run()
        other=sup.root/'another-plan';other.mkdir()
        cp.save(other/'state.json',{'status':'STOPPED'})
        with self.assertRaisesRegex(cp.PipelineError,'Another unfinished'):
            sup.run()


if __name__=='__main__':
    unittest.main()
