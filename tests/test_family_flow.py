import os
from pathlib import Path
import signal
import sys
import tempfile
import unittest
from argparse import Namespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import family_flow as flow


class FamilyFlowTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_scan_uses_subgroup_representatives_and_skips_completed_families(self):
        groups = [('H1',['a','b','c']), ('H2',['d']), ('H3',['e'])]
        files = self.root/'prepared/filesdir'
        files.mkdir(parents=True)
        for n in 'abcde':
            (files/n).write_text('>'+n+'\nMTPA\n')
        completed = self.root/'families/2/outputs.json'
        completed.parent.mkdir(parents=True)
        completed.write_text('{}')
        args = Namespace(clust='hog+revolutionhtl', th=1, pj=1, db=str(self.root))
        decisions = {0:{'groups':[['a','c'],['b']]}, 1:{'groups':[['d']]}}
        plans = flow.plan_scans(args, self.root, range(3), groups, decisions, self.root)
        folder = self.root/'scan'

        def scan(cmd):
            headers = [line for line in Path(cmd[-1]).read_text().splitlines() if line.startswith('>')]
            self.assertEqual(headers, ['>a','>b','>d'])
            Path(cmd[cmd.index('--tblout')+1]).write_text('domain PF01 b hit\n')

        with patch.object(flow.cs,'find_tool',return_value='hmmscan'), patch.object(flow.cs,'run',side_effect=scan) as ran:
            flow.scan_case(args,self.root,range(3),groups,folder,plans)
        ran.assert_called_once()
        self.assertEqual((folder/'0').read_text(),'domain PF01 b hit\n')
        self.assertEqual((folder/'1').read_text(),'')
        self.assertFalse((folder/'2').exists())

    def test_partition_preserves_families(self):
        groups = [('a', list(range(8))), ('b', [9]), ('c', [10]), ('d', [11])]
        self.assertEqual(flow.allocate(groups, 2), [[0], [1, 2, 3]])
        self.assertEqual(flow.allocate(groups, 200), [[0], [1], [2], [3]])

    def test_case_zero_defaults_to_one(self):
        self.assertEqual(flow.allocate([('a', ['x']), ('b', ['y'])], 0), [[0, 1]])

    def test_prepared_case_limit_and_resume(self):
        groups = [('a', ['a']), ('b', ['b']), ('c', ['c'])]
        for label, limit, expected in [('default', None, 3), ('explicit', 2, 2),
                                       ('oversize', 10, 3), ('serial', 1, 1)]:
            with self.subTest(label=label):
                state = self.root / label
                state.mkdir()
                manifest = state / 'case_commands/manifest.json'
                args = Namespace(case=8, max_active_cases=limit, node_scratch=False,
                                 workdir=str(state))
                with patch.object(flow.cs, 'step0_annotate'), patch.object(flow.cs, 'step0_coregene'), \
                     patch.object(flow.cs, 'read_qid', return_value=[(n,) for n in 'abc']), \
                     patch.object(flow.cs, 'group_by_clust', return_value=(groups, None)):
                    data = flow.prepare(args, 'multigenomes', lambda _: None, state, manifest)
                self.assertEqual(data['case_n'], 3)
                self.assertEqual(data['max_active_cases'], expected)
                args.max_active_cases = None
                resumed = flow.prepare(args, 'multigenomes', None, state, manifest)
                flow.check_config(args, 'multigenomes', resumed)
                self.assertEqual(resumed['max_active_cases'], expected)

    def test_merged_evidence_release_and_interrupted_reassembly(self):
        dest = self.root / 'global'
        raw = self.root / 'families/1/filesdir/n__1@@9_2refseq_merged'
        raw.parent.mkdir(parents=True)
        raw.write_bytes(b'>hit\n Score = 20 bits\n')
        archive = dest / '_run' / raw.name
        archive.parent.mkdir(parents=True)
        os.link(raw, archive)
        public = dest / 'sample_dir/blastdir' / raw.name
        public.parent.parent.mkdir()
        flow.publish_merged_evidence(dest, [(raw, public)])
        self.assertFalse(public.is_symlink())
        self.assertEqual(public.stat().st_nlink, 1)
        for link in (archive, raw):
            self.assertTrue(link.is_symlink())
            self.assertFalse(os.path.isabs(os.readlink(link)))
            self.assertEqual(link.resolve(), public.resolve())
        flow.restore_merged_checkpoints(self.root, dest)
        self.assertFalse(raw.is_symlink())
        flow.remove(dest)
        self.assertEqual(raw.read_bytes(), b'>hit\n Score = 20 bits\n')

    def test_finalized_merged_evidence_remains_a_regular_result(self):
        dest = self.root / 'global'
        dest.mkdir()
        (dest / '.finalized').touch()
        raw = self.root / 'empty_2refseq_merged'
        raw.touch()
        public = dest / 'blastdir' / raw.name
        flow.publish_merged_evidence(dest, [(raw, public)])
        self.assertFalse(public.is_symlink())
        self.assertEqual(public.read_bytes(), b'')
        self.assertEqual(raw.resolve(), public.resolve())
        self.assertFalse((dest / '_run').exists())

    def test_supplemental_ids_use_global_sort_and_primary_precedence(self):
        folders = [self.root / n for n in ('a', 'b')]
        for path in folders:
            path.mkdir()
        (folders[0] / 'Database_sequences_id.txt').write_text('a\textra\nz\tz\n')
        (folders[1] / 'primary.tsv').write_text('a\tprimary\n')
        (folders[1] / 'Database_sequences_id.txt').write_text('b\tb\n')
        out = self.root / 'ids'
        flow.merge_database_ids(folders, out)
        self.assertEqual(out.read_text(), 'a\tprimary\nb\tb\nz\tz\n')

    def test_killed_worker_leaves_bounded_reusable_space(self):
        pid = os.fork()
        if pid == 0:
            with flow.storage_slot(self.root, 1, 1, False) as (scratch, staging):
                (scratch / 'large').write_bytes(b'X' * 4096)
                staging.mkdir()
                os.kill(os.getpid(), signal.SIGKILL)
            os._exit(3)
        self.assertEqual(os.WTERMSIG(os.waitpid(pid, 0)[1]), signal.SIGKILL)
        with flow.storage_slot(self.root, 2, 1, False) as (scratch, staging):
            self.assertEqual(list(scratch.iterdir()), [])
            self.assertFalse(staging.exists())

    def test_scratch_rejects_same_device(self):
        with patch.dict(os.environ, {'HGTSTART_NODE_SCRATCH': str(self.root)}):
            with self.assertRaisesRegex(RuntimeError, 'distinct'):
                with flow.storage_slot(self.root, 1, 1, True):
                    pass

    def test_node_scratch_is_on_other_filesystem(self):
        local = Path('/dev/shm')
        if not local.is_dir() or local.stat().st_dev == self.root.stat().st_dev:
            self.skipTest('requires two filesystems')
        with tempfile.TemporaryDirectory(dir=local) as tmp, patch.dict(os.environ, {'HGTSTART_NODE_SCRATCH': tmp}):
            with flow.storage_slot(self.root, 1, 1, True) as (scratch, staging):
                self.assertNotEqual(scratch.stat().st_dev, staging.parent.stat().st_dev)
                (scratch / 'pool').write_bytes(b'x' * 4096)
                self.assertFalse(list(self.root.rglob('pool')))

    def test_only_first_line_done_counts(self):
        status = flow.receipt(self.root, 1, 7)
        flow.atomic(status, 'WAITING_FOR_STORAGE\n')
        self.assertFalse(flow.done(status))
        flow.atomic(status, 'FAILED\nDONE\n')
        self.assertFalse(flow.done(status))
        flow.atomic(status, 'DONE\n')
        self.assertTrue(flow.done(status))


if __name__ == '__main__':
    unittest.main()
