"""Check that case command generation schedules steps 2 and 3 separately."""
import os
import tempfile
import unittest
from types import SimpleNamespace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
import sys
sys.path.insert(0, str(ROOT / 'lib'))
import case_commands as cc
import case_pipeline as cp


class SplitStageTests(unittest.TestCase):
    def test_phases_split(self):
        self.assertEqual(cp.phases('0123'), ['0', '1', '2', '3'])
        self.assertEqual(cp.phases('012345'), ['0', '1', '2', '3', '4', '5'])
        self.assertEqual(cp.phases('all'), ['0', '1', '2', '3', '4', '5'])
        self.assertEqual(cp.phases('23'), ['2', '3'])

    def test_generator_stages_step0_mode(self):
        self.assertEqual(cc.stages('0'), ['0', '1', '2', '3'])
        self.assertEqual(cc.stages('0123'), ['0', '1', '2', '3'])

    def test_command_groups_emit_separate_step2_step3(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp) / 'wd'
            work.mkdir()
            args = SimpleNamespace(step='0123', case=494, case_id=0,
                                   workdir=str(work))
            argv = ['-mode', 'multiseqs', '-fl', 'x.faa', '-db', 'db',
                    '-step', '0123', '-case', '494', '-workdir', str(work)]
            groups = cc.command_groups(args, 'multiseqs', argv, str(ROOT))
            self.assertEqual([g['step'] for g in groups], ['0', '1', '2', '3'])
            for g in groups:
                self.assertEqual(len(g['commands']), 494)
                self.assertTrue(g['sharded'])

    def test_publish_writes_per_step_files_without_step23(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp) / 'wd'
            work.mkdir()
            args = SimpleNamespace(step='0123', case=4, case_id=0,
                                   workdir=str(work), th=2, pj=2)
            argv = ['-mode', 'multiseqs', '-fl', 'x.faa', '-db', 'db',
                    '-step', '0123', '-case', '4', '-workdir', str(work)]
            import contextlib, io
            with contextlib.redirect_stdout(io.StringIO()), \
                    contextlib.redirect_stderr(io.StringIO()):
                cc.publish(args, 'multiseqs', argv, str(ROOT), prepared=None)
            folder = work / 'case_commands'
            names = sorted(p.name for p in folder.iterdir() if p.name.endswith('.commands.sh'))
            self.assertEqual(names, ['step0.commands.sh', 'step1.commands.sh',
                                     'step2.commands.sh', 'step3.commands.sh'])
            self.assertFalse((folder / 'step23.commands.sh').exists())
            manifest = cp.load(folder / 'manifest.json')
            self.assertEqual([s['step'] for s in manifest['stages']],
                             ['0', '1', '2', '3'])

    def test_v6_rejects_removed_multistep_selector(self):
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            result = subprocess.run([sys.executable, str(ROOT / 'callers/multigenomes'),
                                     '-db', '/nonexistent/db', '-fl', '/tmp/a.fa', '-id', '1',
                                     '--step', '23', '--case', '3', '--workdir', tmp],
                                    capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('Use --step 0, 1, 2 or all', result.stderr)
            self.assertFalse((Path(tmp) / 'case_commands/manifest.json').exists())


if __name__ == '__main__':
    unittest.main(verbosity=2)
