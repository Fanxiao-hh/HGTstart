"""Exercise -sss cleanup through the real Step 1 worker lifecycle."""
import contextlib
import io
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
import caller_steps as steps


class Step1CleanupTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.groups_dir = self.work / 'groups'
        self.groups_dir.mkdir()
        (self.work / 'filesdir').mkdir()
        self.groups = [('hog%d' % i, ['n__%d@@201' % i]) for i in range(4)]
        fasta = ''
        qid = ''
        for i, (_, members) in enumerate(self.groups):
            seq = '>%s\nMAAA\n' % members[0]
            fasta += seq
            (self.groups_dir / ('g%d.fa' % i)).write_text(seq)
            qid += '\t'.join([members[0], 'Host--p%d@@201' % i, 'p%d' % i,
                              'proteins.faa', 'x', 'x', 'x', 'x']) + '\n'
        self.all_faa = self.work / 'filesdir/all.faa'
        self.all_faa.write_text(fasta)
        self.qid = self.work / 'Query_sequences_id.txt'
        self.qid.write_text(qid)
        self.pfam = self.work / 'Pfam.hmm'
        self.pfam.write_text('mock Pfam\n')
        self.scans = []
        self.builds = []
        self.fail_gid = None
        self.fail_scan = False
        self.fail_merge = False

    def args(self, case_id=1, sss=True, pj=1):
        return SimpleNamespace(workdir=str(self.work), qid_file=str(self.qid),
                               db=str(self.work / 'db'), clust='none',
                               th=1, pj=pj, case=2 if case_id else 0,
                               case_id=case_id, pfam_db=str(self.pfam),
                               resume=False, force=False, sst='diamond',
                               savestoragespace=sss,
                               groups_tsv=str(self.groups_dir / 'groups.tsv'))

    def fake_run(self, cmd, **kwargs):
        if '--tblout' in cmd:
            query = Path(cmd[-1])
            self.assertTrue(query.is_file())
            self.scans.append(str(query))
            Path(cmd[cmd.index('--tblout') + 1]).write_text('# mock table\n')
            Path(cmd[cmd.index('-o') + 1]).write_text('scan diagnostics\n')
            if self.fail_scan:
                raise SystemExit(9)
        else:
            query = Path(cmd[cmd.index('-q') + 1])
            gid = int(query.stem[1:])
            self.builds.append(gid)
            if gid == self.fail_gid:
                raise SystemExit(7)
            subdb = Path(cmd[cmd.index('-o') + 1]) / 'subdb'
            subdb.mkdir(parents=True, exist_ok=True)
            (subdb / 'subdb_list.txt').write_text('mock database\n')
        return 0

    def fake_merge(self, args, strict=False):
        if self.fail_merge:
            raise RuntimeError('merge failed')
        Path(args.groups_tsv).write_text('merged\n')

    def run_step(self, args):
        with patch.object(steps, 'group_by_clust', return_value=(self.groups, None)), \
                patch.object(steps, 'run', side_effect=self.fake_run), \
                patch.object(steps, 'merge_step1', side_effect=self.fake_merge), \
                contextlib.redirect_stdout(io.StringIO()):
            steps.step1_buildhog(args)

    def scan_paths(self, tag='case1'):
        table = self.groups_dir / ('hmmscan_%s.tblout' % tag)
        return table, Path(str(table) + '.sig'), Path(str(table) + '.log')

    def assert_original_fastas(self):
        self.assertTrue(self.all_faa.is_file())
        for i in range(4):
            self.assertTrue((self.groups_dir / ('g%d.fa' % i)).is_file())

    def test_success_removes_only_own_log_and_temporary_fasta(self):
        other = [self.groups_dir / ('hmmscan_case2' + suffix)
                 for suffix in ('.faa', '.tblout', '.tblout.sig', '.tblout.log')]
        for path in other:
            path.write_text('another worker\n')
        self.run_step(self.args(pj=2))
        table, sig, log = self.scan_paths()
        self.assertTrue(table.is_file())
        self.assertTrue(sig.is_file())
        self.assertFalse(log.exists())
        self.assertFalse((self.groups_dir / 'hmmscan_case1.faa').exists())
        self.assertEqual(sorted(self.builds), [0, 1])
        for path in other:
            self.assertEqual(path.read_text(), 'another worker\n')
        self.assertEqual(steps.read_case_status(str(self.work), 1, 1)[0], 'DONE')
        self.assert_original_fastas()

    def test_without_sss_keeps_scan_inputs_and_report(self):
        self.run_step(self.args(sss=False))
        self.assertTrue(self.scan_paths()[2].is_file())
        self.assertTrue((self.groups_dir / 'hmmscan_case1.faa').is_file())
        self.assert_original_fastas()

    def test_failed_build_preserves_files_then_resume_reuses_scan(self):
        self.fail_gid = 1
        args = self.args(pj=2)
        with self.assertRaises(SystemExit):
            self.run_step(args)
        self.assertTrue(self.scan_paths()[2].is_file())
        self.assertTrue((self.groups_dir / 'hmmscan_case1.faa').is_file())
        status_file = Path(steps.progress_status_file(str(self.work), 1, 1))
        self.assertEqual(status_file.read_text().splitlines()[0], 'FAILED')
        self.fail_gid = None
        args.resume = True
        self.run_step(args)
        self.assertEqual(len(self.scans), 1)
        self.assertEqual(sorted(self.builds), [0, 1, 1])
        self.assertFalse(self.scan_paths()[2].exists())
        self.assertFalse((self.groups_dir / 'hmmscan_case1.faa').exists())
        self.assertEqual(steps.read_case_status(str(self.work), 1, 1)[0], 'DONE')
        self.assert_original_fastas()

    def test_resume_after_cleanup_recreates_fasta_without_rescanning(self):
        args = self.args()
        self.run_step(args)
        args.resume = True
        cleanup = steps._cleanup_step1_hmmscan
        recreated = []

        def inspect_then_clean(args, table, scan, case_id):
            recreated.append(Path(scan).read_text())
            return cleanup(args, table, scan, case_id)

        with patch.object(steps, '_cleanup_step1_hmmscan', side_effect=inspect_then_clean):
            self.run_step(args)
        self.assertEqual(len(recreated), 1)
        self.assertEqual(recreated[0].count('>'), 2)
        self.assertEqual(len(self.scans), 1)
        self.assertEqual(self.builds, [0, 1])
        self.assertTrue(self.scan_paths()[0].is_file())
        self.assertTrue(self.scan_paths()[1].is_file())

    def test_failed_scan_keeps_fasta_and_diagnostic_report(self):
        self.fail_scan = True
        with self.assertRaises(SystemExit):
            self.run_step(self.args())
        self.assertTrue(self.scan_paths()[2].is_file())
        self.assertTrue((self.groups_dir / 'hmmscan_case1.faa').is_file())
        self.assertEqual(self.builds, [])

    def test_nonsharded_run_keeps_all_faa_and_resume_cache(self):
        self.run_step(self.args(case_id=0))
        table, sig, log = self.scan_paths('all')
        self.assertTrue(table.is_file())
        self.assertTrue(sig.is_file())
        self.assertFalse(log.exists())
        self.assert_original_fastas()

    def test_nonsharded_merge_failure_keeps_report(self):
        self.fail_merge = True
        with self.assertRaisesRegex(RuntimeError, 'merge failed'):
            self.run_step(self.args(case_id=0))
        self.assertTrue(self.scan_paths('all')[2].is_file())
        self.assert_original_fastas()

    def test_cleanup_error_warns_without_failing_successful_worker(self):
        remove = steps.os.remove
        log = str(self.scan_paths()[2])

        def fail_log_only(path):
            if path == log:
                raise PermissionError('read-only report')
            return remove(path)

        error = io.StringIO()
        with patch.object(steps.os, 'remove', side_effect=fail_log_only), \
                contextlib.redirect_stderr(error):
            self.run_step(self.args())
        self.assertIn('[WARN] step1 completed', error.getvalue())
        self.assertTrue(Path(log).is_file())
        self.assertFalse((self.groups_dir / 'hmmscan_case1.faa').exists())
        self.assertEqual(steps.read_case_status(str(self.work), 1, 1)[0], 'DONE')


if __name__ == '__main__':
    unittest.main()
