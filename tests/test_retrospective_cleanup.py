"""Exercise storage reclamation across successful, failed, resumed and archived runs."""
import contextlib
import copy
import io
from pathlib import Path
import runpy
import shutil
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
import caller_steps as steps
import storage_cleanup
import test_step1_cleanup as step1_fixture


class RetrospectiveStep1Tests(unittest.TestCase):
    def setUp(self):
        self.fixture = step1_fixture.Step1CleanupTests()
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)
        self.work = self.fixture.work

    def test_later_step_boundary_cleans_previous_case_without_touching_failed_case(self):
        first = self.fixture.args(sss=False)
        self.fixture.run_step(first)
        failed = self.fixture.args(case_id=2, sss=False)
        self.fixture.fail_gid = 3
        with self.assertRaises(SystemExit):
            self.fixture.run_step(failed)
        next_step = copy.copy(first)
        next_step.savestoragespace = True
        next_step.force = True
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            steps.gate_previous_step(next_step, 1)
        self.assertFalse((self.work / 'groups/hmmscan_case1.faa').exists())
        self.assertFalse(self.fixture.scan_paths('case1')[2].exists())
        self.assertTrue((self.work / 'groups/hmmscan_case2.faa').exists())
        self.assertTrue(self.fixture.scan_paths('case2')[2].exists())
        self.fixture.assert_original_fastas()

    def test_nonsharded_previous_run_is_cleaned_and_not_counted_as_case(self):
        args = self.fixture.args(case_id=0, sss=False)
        self.fixture.run_step(args)
        self.assertEqual(steps.step_case_count(str(self.work), 1), 0)
        args.savestoragespace = True
        steps.gate_previous_step(args, 1)
        self.assertFalse(self.fixture.scan_paths('all')[2].exists())
        self.fixture.assert_original_fastas()

    def test_running_step_lock_and_missing_output_prevent_reclamation(self):
        args = self.fixture.args(sss=False)
        self.fixture.run_step(args)
        args.savestoragespace = True
        with storage_cleanup.step_lock(str(self.work), 1):
            steps.cleanup_completed_steps(args)
        self.assertTrue(self.fixture.scan_paths()[2].exists())
        (self.work / 'groups/g0/subdb/subdb_list.txt').unlink()
        steps.cleanup_completed_steps(args)
        self.assertTrue(self.fixture.scan_paths()[2].exists())
        self.assertTrue((self.work / 'groups/hmmscan_case1.faa').exists())

    def test_legacy_done_case_requires_matching_signature_and_subdb(self):
        args = self.fixture.args(sss=False)
        self.fixture.run_step(args)
        Path(storage_cleanup.receipt_path(str(self.work), 1, 'case1')).unlink()
        args.savestoragespace = True
        signature = self.fixture.scan_paths()[1]
        original = signature.read_text()
        signature.write_text('invalid signature\n')
        steps.cleanup_completed_steps(args)
        self.assertTrue(self.fixture.scan_paths()[2].exists())
        signature.write_text(original)
        steps.cleanup_completed_steps(args)
        self.assertFalse(self.fixture.scan_paths()[2].exists())


class RetrospectiveStep2Tests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.work = Path(self.tmp.name)
        (self.work / 'groups').mkdir()
        (self.work / 'filesdir').mkdir()
        self.reps = ['n__%d@@201' % i for i in range(4)]
        qid = []
        groups = []
        for i, rep in enumerate(self.reps):
            qid.append('\t'.join([rep, 'Host--p%d@@201' % i, 'p%d' % i,
                                  'proteins.faa', 'x', 'x', 'hog%d' % i, 'x', 'NA',
                                  'FLANKING' if i == 3 else 'TARGET']))
            groups.append('%d\t%s\t%s\t%d' % (i, rep, rep, i))
            folder = self.work / 'groups' / ('g%d' % i) / 'subdb'
            folder.mkdir(parents=True)
            if i == 3:
                pool = folder.parent / 'round2'
                pool.mkdir()
                (pool/'round2.faa').write_text('>n__1@@42\nMAAA\n')
                (pool/'round2.faa.dmnd').touch()
            (folder / 'subdb_list.txt').write_text('p0\t1\n')
            (folder.parent / 'search_db.faa').write_text('>n__hit@@42\nMAAA\n')
            (self.work / 'filesdir' / rep).write_text('>%s\nMAAA\n' % rep)
        (self.work / 'Query_sequences_id.txt').write_text('\n'.join(qid) + '\n')
        (self.work / 'groups/groups.tsv').write_text('\n'.join(groups) + '\n')
        self.fail_gid = None
        self.no_tree_gid = None
        self.builds = []

    def args(self, case_id=0, sss=False):
        return SimpleNamespace(workdir=str(self.work), qid_file=str(self.work / 'Query_sequences_id.txt'),
                               groups_tsv=str(self.work / 'groups/groups.tsv'),
                               scandb_dir=str(self.work / 'groups'), db=str(self.work / 'database'),
                               th=1, pj=2, case=2 if case_id else 0, case_id=case_id, step='2',
                               align='mafft', tbt='fasttree', sst='diamond', resume=False,
                               no_probe=True, no_throttle=True, force=False,
                               savestoragespace=sss, hid_species={})

    def fake_build(self, cmd, **kwargs):
        out = Path(cmd[cmd.index('-o') + 1])
        gid = int(out.name[3:])
        self.builds.append(gid)
        rep = self.reps[gid]
        out.mkdir(exist_ok=True)
        (out / 'search.tmp').write_text('large disposable search\n')
        if gid == 3:
            self.assertIn('-round2-db', cmd)
            (out / (rep + '_2refseq_merged')).touch()
        (out / (rep + '_2refseq_ex')).write_text('')
        (out / (rep + '_2refseq_hmm')).write_text('Query= %s\n>n__hit@@42\nScore= 20\n' % rep)
        if gid == self.fail_gid:
            return 7
        if '--search-only' not in cmd:
            (out / 'short2long.tsv').write_text('n__hit@@42\tOther--hit@@42\n')
            (out / (rep + '.phy.txt')).write_text('2 4\n%s MAAA\nn__hit--42 MAAA\n' % rep.replace('@@', '--'))
            if gid != self.no_tree_gid:
                (out / (rep + '.treefile')).write_text('(Host--p%d@@201,Other--hit@@42);\n' % gid)
        return 0

    def run_step(self, args):
        with patch.object(steps, 'merge_step1'), patch.object(steps.ex_step2, 'prepare', return_value={}), \
                patch.object(steps, 'run', side_effect=self.fake_build), \
                contextlib.redirect_stdout(io.StringIO()):
            steps.step2_buildtree(args)

    def cleanup(self, args, before_step=6):
        args.savestoragespace = True
        with contextlib.redirect_stdout(io.StringIO()):
            steps.cleanup_completed_steps(args, before_step)

    def remove_new_step2_artifacts(self):
        """Old callers kept final alignments exclusively inside bt_<gid>."""
        shutil.rmtree(self.work / '.cleanup/step2')
        # Reconstruct legacy byte-for-byte tree copies, without projection receipts.
        names = {r[0]: r[1] for r in steps.read_qid(str(self.work / 'Query_sequences_id.txt'))}
        for line in (self.work / 'groups/groups.tsv').read_text().splitlines():
            gid, rep, members, _ = line.split('\t')
            folder = self.work / ('bt_' + gid)
            (folder / 'member_projection.json').unlink(missing_ok=True)
            source = folder / (rep + '.treefile')
            if source.exists():
                for member in members.split(','):
                    shutil.copyfile(source, self.work / 'treedir' / (names[member] + '.treefile'))
        for path in (self.work / 'filesdir').glob('*.phy.txt'):
            path.unlink()

    def test_later_sss_removes_only_numeric_completed_directories_and_keeps_outputs(self):
        args = self.args()
        self.run_step(args)
        unrelated = [self.work / 'bt_custom', self.work / 'filesdir/bt_n__0@@201', self.work / '_run/keep']
        for path in unrelated:
            path.mkdir(parents=True)
            (path / 'keep').write_text('unrelated\n')
        self.cleanup(args, 3)
        for gid in range(4):
            self.assertFalse((self.work / ('bt_%d' % gid)).exists())
            self.assertTrue((self.work / 'filesdir' / (self.reps[gid] + ('_2refseq_merged' if gid == 3 else '_2refseq_hmm'))).is_file())
        for gid in range(3):
            self.assertTrue((self.work / 'treedir' / ('Host--p%d@@201.treefile' % gid)).is_file())
            self.assertTrue((self.work / 'filesdir' / (self.reps[gid] + '.phy.txt')).is_file())
        for path in unrelated:
            self.assertTrue((path / 'keep').is_file())
        self.assertIn('Other--hit@@42', (self.work / 'Database_sequences_id.txt').read_text())

    def test_direct_sss_copies_alignment_before_removing_buildtree_directory(self):
        self.run_step(self.args(sss=True))
        self.assertFalse((self.work / 'bt_0').exists())
        self.assertTrue((self.work / 'filesdir' / (self.reps[0] + '.phy.txt')).is_file())

    def test_failed_case_preserves_every_case_directory_while_done_sibling_is_cleaned(self):
        self.run_step(self.args(case_id=1))
        self.fail_gid = 2
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            self.run_step(self.args(case_id=2))
        self.cleanup(self.args())
        self.assertFalse((self.work / 'bt_0').exists())
        self.assertFalse((self.work / 'bt_1').exists())
        self.assertTrue((self.work / 'bt_2').exists())
        self.assertTrue((self.work / 'bt_3').exists())

    def test_running_status_and_active_step_lock_prevent_cleanup(self):
        args = self.args()
        self.run_step(args)
        with storage_cleanup.step_lock(str(self.work), 2):
            self.cleanup(args)
        self.assertTrue((self.work / 'bt_0').exists())
        steps.mark_case_start(str(self.work), 2, 0)
        self.cleanup(args)
        self.assertTrue((self.work / 'bt_0').exists())

    def test_missing_or_modified_durable_outputs_preserve_corresponding_directory(self):
        args = self.args()
        self.run_step(args)
        (self.work / 'treedir/Host--p0@@201.treefile').unlink()
        (self.work / 'filesdir' / (self.reps[1] + '_2refseq_hmm')).write_text('different run\n')
        self.cleanup(args)
        self.assertTrue((self.work / 'bt_0').exists())
        self.assertTrue((self.work / 'bt_1').exists())
        self.assertFalse((self.work / 'bt_2').exists())

    def test_uncommitted_short2long_preserves_tree_directories(self):
        args = self.args()
        self.run_step(args)
        (self.work / 'Database_sequences_id.txt').write_text('n__unrelated@@42\tx\n')
        self.cleanup(args)
        self.assertTrue((self.work / 'bt_0').exists())
        self.assertFalse((self.work / 'bt_3').exists())

    def test_missing_tree_is_not_mistaken_for_completed_subgroup(self):
        self.no_tree_gid = 0
        with contextlib.redirect_stderr(io.StringIO()):
            self.run_step(self.args(sss=True))
        self.assertTrue((self.work / 'bt_0').exists())
        self.assertFalse((self.work / 'bt_1').exists())

    def test_resume_recollects_then_cleanup_deletes_without_rebuilding(self):
        args = self.args()
        self.run_step(args)
        args.resume = True
        args.savestoragespace = True
        self.run_step(args)
        self.assertEqual(sorted(self.builds), list(range(4)))
        self.assertFalse((self.work / 'bt_0').exists())

    def test_step5_sss_reclaims_archived_directories_after_verified_collation(self):
        args = self.args()
        self.run_step(args)
        with contextlib.redirect_stdout(io.StringIO()):
            steps.step4_collate(args)
        self.assertTrue((self.work / '_run/bt_0').is_dir())
        self.assertIn('MAAA', (self.work / 'alignmentdir/p0.fas').read_text())
        self.assertIn('Score= 20', (self.work / 'blastdir/p0.blast.out').read_text())
        args.savestoragespace = True
        with contextlib.redirect_stdout(io.StringIO()):
            steps.gate_previous_step(args, 4)
        self.assertFalse((self.work / '_run/bt_0').exists())
        self.assertTrue((self.work / '_run' / self.reps[0]).is_file())
        self.assertTrue((self.work / 'alignmentdir/p0.fas').is_file())

    def test_changed_collated_alignment_prevents_archive_reclamation(self):
        args = self.args()
        self.run_step(args)
        with contextlib.redirect_stdout(io.StringIO()):
            steps.step4_collate(args)
        (self.work / 'alignmentdir/p0.fas').write_text('different alignment\n')
        self.cleanup(args)
        self.assertTrue((self.work / '_run/bt_0').exists())
        self.assertFalse((self.work / '_run/bt_1').exists())

    def test_legacy_done_case_is_adopted_only_with_durable_copies(self):
        args = self.args(case_id=1)
        self.run_step(args)
        shutil.rmtree(self.work / '.cleanup/step2')
        (self.work / 'treedir/Host--p0@@201.treefile').unlink()
        self.cleanup(args)
        self.assertTrue((self.work / 'bt_0').exists())
        self.assertFalse((self.work / 'bt_1').exists())

    def test_true_legacy_layout_preserves_alignment_bytes_for_timehgt_before_cleanup(self):
        # An extra member shares the representative's alignment; its sequence IDs
        # must stay identical to the tree, even though its destination name differs.
        member = 'n__4@@201'
        groups = self.work / 'groups/groups.tsv'
        groups.write_text(groups.read_text().replace(
            '0\t%s\t%s\t0' % (self.reps[0], self.reps[0]),
            '0\t%s\t%s,%s\t0' % (self.reps[0], self.reps[0], member)))
        with (self.work / 'Query_sequences_id.txt').open('a') as stream:
            stream.write('%s\tHost--p4@@201\tp4\tproteins.faa\tx\tx\thog0\tx\tNA\tTARGET\n' % member)
        args = self.args()
        self.run_step(args)
        original = {rep: (self.work / ('bt_%d' % gid) / (rep + '.phy.txt')).read_bytes()
                    for gid, rep in enumerate(self.reps[:3])}
        self.remove_new_step2_artifacts()
        # The oldest non-sharded runs did not record an 'all' progress status.
        shutil.rmtree(self.work / '.progress/step2')
        (self.work / 'HGT_final_info.txt').write_text('#Fullname\tGene\n')
        self.cleanup(args, 3)
        for rep, expected in original.items():
            self.assertEqual((self.work / 'filesdir' / (rep + '.phy.txt')).read_bytes(), expected)
        self.assertEqual((self.work / 'filesdir' / (member + '.phy.txt')).read_bytes(),
                         original[self.reps[0]])
        self.assertFalse(list(self.work.glob('bt_*')))
        self.assertFalse(list((self.work / 'filesdir').glob('.legacy-alignment-*')))
        timehgt = runpy.run_path(str(ROOT / 'blocks/timeHGT'))
        sites, path, source = timehgt['resolve_alignment'](
            str(self.work), {'GeneName': 'Host--p4@@201'},
            {'Host--p0@@201', 'Other--hit@@42'})
        self.assertEqual((sites, source), (4, 'observed_alignment'))
        self.assertEqual(Path(path), (self.work / 'filesdir' / (member + '.phy.txt')).resolve())

    def test_legacy_alignment_recovery_waits_for_inactive_successful_workers(self):
        args = self.args()
        self.run_step(args)
        self.remove_new_step2_artifacts()
        with storage_cleanup.step_lock(str(self.work), 2):
            self.cleanup(args)
        self.assertFalse(list((self.work / 'filesdir').glob('*.phy.txt')))
        self.assertTrue((self.work / 'bt_0').is_dir())
        steps.mark_case_failed(str(self.work), 2, 0)
        self.cleanup(args)
        self.assertFalse(list((self.work / 'filesdir').glob('*.phy.txt')))
        self.assertTrue((self.work / 'bt_0').is_dir())

    def test_legacy_alignment_recovery_requires_other_outputs_and_committed_ids(self):
        args = self.args()
        self.run_step(args)
        self.remove_new_step2_artifacts()
        (self.work / 'treedir/Host--p0@@201.treefile').unlink()
        (self.work / 'filesdir' / (self.reps[1] + '_2refseq_hmm')).write_text('different run\n')
        (self.work / 'Database_sequences_id.txt').write_text('unrelated\tOther--unrelated@@42\n')
        self.cleanup(args)
        for gid in range(3):
            self.assertTrue((self.work / ('bt_%d' % gid)).is_dir())
        self.assertFalse(list((self.work / 'filesdir').glob('*.phy.txt')))

    def test_legacy_alignment_recovery_keeps_existing_files_and_rejects_symlink_source(self):
        args = self.args()
        self.run_step(args)
        self.remove_new_step2_artifacts()
        existing = self.work / 'filesdir' / (self.reps[0] + '.phy.txt')
        existing.write_bytes(b'existing alignment from another run\n')
        source = self.work / 'bt_1' / (self.reps[1] + '.phy.txt')
        source.rename(self.work / 'retained-alignment')
        source.symlink_to(self.work / 'retained-alignment')
        self.cleanup(args)
        self.assertEqual(existing.read_bytes(), b'existing alignment from another run\n')
        self.assertTrue((self.work / 'bt_0').is_dir())
        self.assertTrue((self.work / 'bt_1').is_dir())
        self.assertFalse((self.work / 'filesdir' / (self.reps[1] + '.phy.txt')).exists())
        self.assertFalse((self.work / 'bt_2').exists())

    def test_legacy_completed_case_cannot_claim_untracked_sibling_outputs(self):
        self.run_step(self.args(case_id=1))
        self.run_step(self.args(case_id=2))
        shutil.rmtree(self.work / '.cleanup/step2')
        Path(steps.progress_status_file(str(self.work), 2, 2)).unlink()
        self.cleanup(self.args())
        self.assertFalse((self.work / 'bt_0').exists())
        self.assertTrue((self.work / 'bt_2').exists())
        self.assertTrue((self.work / 'bt_3').exists())

    def test_step4_sss_cleans_before_collation_without_losing_alignment(self):
        args = self.args()
        self.run_step(args)
        args.savestoragespace = True
        with contextlib.redirect_stdout(io.StringIO()):
            steps.step4_collate(args)
        self.assertFalse((self.work / 'bt_0').exists())
        self.assertFalse((self.work / '_run/bt_0').exists())
        self.assertIn('MAAA', (self.work / 'alignmentdir/p0.fas').read_text())

    def test_collation_does_not_move_inputs_of_failed_or_active_workers(self):
        args = self.args()
        self.run_step(args)
        for active in (True, False):
            with self.subTest(active=active), contextlib.ExitStack() as stack:
                if active:
                    stack.enter_context(storage_cleanup.step_lock(str(self.work), 2))
                else:
                    steps.mark_case_failed(str(self.work), 2, 0)
                stack.enter_context(contextlib.redirect_stderr(io.StringIO()))
                steps.step4_collate(args)
                self.assertTrue((self.work / 'filesdir' / self.reps[0]).is_file())
                self.assertTrue((self.work / 'bt_0').is_dir())
                self.assertFalse((self.work / '_run').exists())

    def test_symlink_target_and_replacement_directory_are_not_deleted(self):
        args = self.args()
        self.run_step(args)
        original = self.work / 'bt_0'
        moved = self.work / 'preserved'
        original.rename(moved)
        original.symlink_to(moved, target_is_directory=True)
        (self.work / 'bt_1').rename(self.work / 'old_bt_1')
        (self.work / 'bt_1').mkdir()
        self.cleanup(args)
        self.assertTrue(original.is_symlink())
        self.assertTrue((moved / 'search.tmp').is_file())
        self.assertTrue((self.work / 'bt_1').is_dir())


class DistributedFlankCleanupTests(unittest.TestCase):
    def test_unknown_or_applied_audit_does_not_authorize_stale_output_removal(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            species = work / 'proteins_dir'
            species.mkdir()
            stale = species / 'HGT_filtered__flanking_info.svg'
            stale.write_text('existing\n')
            (work / 'HGT_final_info.txt').write_text('#Fullname\tGene\nlong\tp0\n')
            (work / 'HGT_context_filter.tsv').write_text('gene\tstatus\treasons\np0\tpassed\tNA\n')
            args = SimpleNamespace(workdir=tmp, hid_species={'p0': 'proteins'}, fls=['proteins.faa'])
            with contextlib.redirect_stdout(io.StringIO()):
                steps.distribute_results(args)
            self.assertEqual(stale.read_text(), 'existing\n')

    def test_fresh_nofilter_or_empty_audit_removes_exact_stale_species_outputs(self):
        for empty in (False, True):
            with self.subTest(empty=empty), tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp)
                species = work / 'proteins_dir'
                species.mkdir()
                for name in ('HGT_filtered__flanking_info', 'HGT_filtered__flanking_info.svg',
                             'HGT_filtered__flanking_info.custom.svg'):
                    (species / name).write_text('stale\n')
                (work / 'HGT_final_info.txt').write_text('#Fullname\tGene\n' + ('' if empty else 'long\tp0\n'))
                (work / 'HGT_context_filter.tsv').write_text('gene\tstatus\treasons\n' +
                    ('' if empty else 'p0\tnot_applied\tnofilter\n'))
                args = SimpleNamespace(workdir=tmp, hid_species={'p0': 'proteins'},
                                       fls=['proteins.faa'])
                with contextlib.redirect_stdout(io.StringIO()):
                    steps.distribute_results(args)
                self.assertFalse((species / 'HGT_filtered__flanking_info').exists())
                self.assertFalse((species / 'HGT_filtered__flanking_info.svg').exists())
                self.assertTrue((species / 'HGT_filtered__flanking_info.custom.svg').exists())
                self.assertEqual((species / 'HGT_context_filter.tsv').read_text(),
                                 (work / 'HGT_context_filter.tsv').read_text())


if __name__ == '__main__':
    unittest.main()
