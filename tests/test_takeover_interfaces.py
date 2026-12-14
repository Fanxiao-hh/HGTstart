"""Check step status, waiting, preparation backups and incremental stage creation."""
import contextlib
import io
import os
import sys
import tempfile
import unittest
from types import SimpleNamespace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
import case_commands as cc
import case_pipeline as cp
import caller_steps as cs


class CheckStepTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.w = Path(self.temp.name)
        (self.w / 'case_commands').mkdir(parents=True)
        cp.save(self.w / 'case_commands' / 'manifest.json', {'version': 1, 'case_n': 4,
                'stages': [{'step': str(s), 'sharded': True, 'path': 'x', 'count': 4}
                           for s in (1, 2, 3)]})

    def receipt(self, step, tag, content):
        p = self.w / '.progress' / ('step%d' % step) / tag
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)

    def test_sharded_done_total_and_missing(self):
        for cid, content in [(1, 'DONE\n'), (2, 'FAILED\nCMD\tx\n'), (3, 'RUNNING\n')]:
            self.receipt(3, 'case%d' % cid, content)
        self.receipt(3, 'case1.policy.json', '{}')  # Ignore auxiliary files.
        done, total, missing = cc.check_step(str(self.w), 3)
        self.assertEqual((done, total), (1, 4))
        self.assertEqual(missing, [2, 3, 4])

    def test_non_sharded_uses_all_marker(self):
        self.receipt(4, 'all', 'DONE\n')
        self.receipt(4, 'case1', 'DONE\n')  # Individual case markers cannot replace the global marker.
        done, total, missing = cc.check_step(str(self.w), 4)
        self.assertEqual((done, total, missing), (1, 1, []))
        self.receipt(5, 'all', '')
        self.assertEqual(cc.check_step(str(self.w), 5), (0, 1, ['all']))

    def test_cli_exit_codes(self):
        self.receipt(1, 'case1', 'DONE\n')
        self.assertEqual(cc.check_step_cli(['--check-step', '1', '--workdir', str(self.w)]), 1)
        for cid in range(1, 5):
            self.receipt(1, 'case%d' % cid, 'DONE\n')
        self.assertEqual(cc.check_step_cli(['--check-step=1', '--workdir=' + str(self.w)]), 0)

    def test_check_step_write_backfills_marker_for_old_runs(self):
        # Older work directories may have complete receipts without a summary.
        # Backfill the marker from those receipts.
        for cid in range(1, 5):
            self.receipt(1, 'case%d' % cid, 'DONE\n')
        self.assertFalse((self.w / '.progress' / 'step1' / 'STEP_COMPLETE.json').exists())
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = cc.check_step_cli(['--check-step', '1', '--workdir', str(self.w), '--write'])
        self.assertEqual(rc, 0)
        self.assertTrue((self.w / '.progress' / 'step1' / 'STEP_COMPLETE.json').is_file())

    def test_manifest_missing_falls_back_to_receipts(self):
        (self.w / 'case_commands' / 'manifest.json').unlink()
        self.receipt(2, 'case1', 'DONE\n')
        self.assertEqual(cc.check_step(str(self.w), 2), (1, 1, []))


class WaitPreviousTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.w = Path(self.temp.name)
        (self.w / 'case_commands').mkdir(parents=True)
        cp.save(self.w / 'case_commands' / 'manifest.json', {'version': 1, 'case_n': 2,
                'stages': [{'step': '1', 'sharded': True, 'path': 'x', 'count': 2}]})
        self.args = SimpleNamespace(workdir=str(self.w))

    def test_wait_times_out_and_raises(self):
        with self.assertRaisesRegex(RuntimeError, 'Step1 is incomplete'):
            cc.wait_previous(self.args, 1, 1)

    def test_wait_succeeds_when_receipts_appear(self):
        for cid in (1, 2):
            p = self.w / '.progress' / 'step1' / ('case%d' % cid)
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text('DONE\n')
        cc.wait_previous(self.args, 1, 1)  # no raise


class RePrepareTests(unittest.TestCase):
    def args(self, step='23'):
        return SimpleNamespace(step=step, case=4, case_id=0, workdir=str(self.w),
                               th=2, pj=2)

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.w = Path(self.temp.name)
        self.argv = ['-mode', 'multiseqs', '-fl', 'x.faa', '-db', 'db',
                     '-step', '23', '-case', '4', '-workdir', str(self.w)]

    def publish_first(self):
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()):
            cc.publish(self.args(), 'multiseqs', self.argv, str(ROOT))

    def test_default_refuses_overwrite(self):
        self.publish_first()
        (self.w / 'case_commands' / 'step2.commands.sh').write_text('changed\n')
        with self.assertRaises(RuntimeError):
            with contextlib.redirect_stdout(io.StringIO()), \
                    contextlib.redirect_stderr(io.StringIO()):
                cc.publish(self.args(), 'multiseqs', self.argv, str(ROOT))

    def test_add_missing_steps_keeps_existing_and_fills_new(self):
        self.publish_first()
        kept = self.w / 'case_commands' / 'step2.commands.sh'
        kept.write_text('tool-customized\n')
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()):
            cc.publish(self.args('3'), 'multiseqs',
                       ['-mode', 'multiseqs', '-fl', 'x.faa', '-db', 'db',
                        '-step', '3', '-case', '4', '-workdir', str(self.w)],
                       str(ROOT), merge=True)
        self.assertEqual(kept.read_text(), 'tool-customized\n')  # Leave existing files unchanged.
        self.assertTrue((self.w / 'case_commands' / 'step3.commands.sh').is_file())
        manifest = cp.load(self.w / 'case_commands' / 'manifest.json')
        steps = sorted(str(s['step']) for s in manifest['stages'])
        self.assertIn('2', steps)   # Preserve existing stages.
        self.assertIn('3', steps)   # Append the missing stage.

    def test_force_prepare_backs_up_and_regenerates(self):
        self.publish_first()
        before = (self.w / 'case_commands' / 'step2.commands.sh').read_text()
        backup = cc.backup_preparation(self.w)
        self.assertIsNotNone(backup)
        self.assertFalse((self.w / 'case_commands').exists())
        self.assertTrue(Path(backup).exists())
        self.publish_first()
        self.assertEqual((self.w / 'case_commands' / 'step2.commands.sh').read_text(), before)


class MissingListTests(unittest.TestCase):
    """Check missing-case lists and rerun commands for both previous-step checks."""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.w = Path(self.temp.name)
        (self.w / 'case_commands').mkdir(parents=True)
        cp.save(self.w / 'case_commands' / 'manifest.json', {'version': 1, 'case_n': 3,
                'stages': [{'step': '1', 'sharded': True, 'path': 'x', 'count': 3}]})
        self.args = SimpleNamespace(workdir=str(self.w), mode_tag='multiseqs', case=3)
        self._argv = sys.argv
        self.addCleanup(setattr, sys, 'argv', self._argv)
        sys.argv = ['caller', '-db', 'dummy', '-quiet', '--step', '2', '--case', '3']

    def receipt(self, step, cid, content):
        p = self.w / '.progress' / ('step%d' % step) / ('case%d' % cid)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)

    def test_require_previous_writes_full_list_and_commands(self):
        self.receipt(1, 1, 'DONE\n')
        self.receipt(1, 2, 'FAILED\nCMD\told-cmd\n')  # Failed cases count as incomplete.
        self.receipt(1, 3, 'RUNNING\n')
        out = io.StringIO()
        with contextlib.redirect_stdout(out), \
                self.assertRaisesRegex(RuntimeError, 'missing_commands.sh'):
            cc.require_previous(self.args, 1)
        self.assertIn('case 2', out.getvalue())
        self.assertIn('case 3', out.getvalue())
        path = self.w / '.progress' / 'step1' / 'missing_commands.sh'
        lines = path.read_text().splitlines()
        self.assertEqual(lines[0], '#!/bin/sh')
        self.assertEqual(lines[2], 'set -e')
        cmds = lines[3:]
        self.assertEqual(len(cmds), 2)
        self.assertTrue(any('--case-id 2' in c for c in cmds))
        self.assertTrue(any('--case-id 3' in c for c in cmds))
        self.assertTrue(all('-mode multiseqs' in c for c in cmds))

    def test_gate_previous_step_writes_list_and_exits(self):
        # Exercise the previous-step check for both single-input modes.
        self.receipt(1, 1, 'DONE\n')
        self.receipt(1, 2, 'FAILED\nCMD\tx\n')
        args = SimpleNamespace(workdir=str(self.w), force=False,
                               savestoragespace=False, mode_tag='singlegenome', case=3)
        out = io.StringIO()
        with contextlib.redirect_stdout(out), \
                self.assertRaises(SystemExit) as ctx:
            cs.gate_previous_step(args, 1)
        self.assertEqual(ctx.exception.code, 2)
        path = self.w / '.progress' / 'step1' / 'missing_commands.sh'
        self.assertTrue(path.is_file())
        self.assertIn('-mode singlegenome', path.read_text())
        self.assertIn('case 2', out.getvalue())


class StepCompleteSummaryTests(unittest.TestCase):
    """Check that the last completed case publishes a step completion marker."""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.w = Path(self.temp.name)
        (self.w / 'case_commands').mkdir(parents=True)
        cp.save(self.w / 'case_commands' / 'manifest.json', {'version': 1, 'case_n': 3,
                'stages': [{'step': '1', 'sharded': True, 'path': 'x', 'count': 3}]})

    def test_last_case_writes_summary(self):
        cs.mark_case_done(str(self.w), 1, 1)
        cs.mark_case_done(str(self.w), 1, 2)
        self.assertFalse((self.w / '.progress' / 'step1' / 'STEP_COMPLETE.json').exists())
        cs.mark_case_done(str(self.w), 1, 3)
        summary = self.w / '.progress' / 'step1' / 'STEP_COMPLETE.json'
        self.assertTrue(summary.is_file())
        data = cp.load(summary)
        self.assertEqual((data['done'], data['total'], data['complete']), (3, 3, True))
        self.assertIn('time', data)

    def test_failed_case_blocks_summary(self):
        cs.mark_case_done(str(self.w), 1, 1)
        cs.mark_case_failed(str(self.w), 1, 2, 'cmd')
        cs.mark_case_done(str(self.w), 1, 3)
        self.assertFalse((self.w / '.progress' / 'step1' / 'STEP_COMPLETE.json').exists())
        done, total, missing = cs.step_complete_summary(str(self.w), 1)
        self.assertEqual((done, total, missing), (2, 3, [2]))

    def test_non_sharded_all_marker_summary(self):
        cs.mark_case_done(str(self.w), 4, 0)
        summary = self.w / '.progress' / 'step4' / 'STEP_COMPLETE.json'
        self.assertTrue(summary.is_file())
        self.assertEqual(cp.load(summary)['total'], 1)

    def test_manifest_missing_falls_back_to_receipt_count(self):
        (self.w / 'case_commands' / 'manifest.json').unlink()
        for cid in (1, 2):
            cs.mark_case_done(str(self.w), 2, cid)
        self.assertEqual(cs.step_complete_summary(str(self.w), 2), (2, 2, []))


if __name__ == '__main__':
    unittest.main(verbosity=2)
