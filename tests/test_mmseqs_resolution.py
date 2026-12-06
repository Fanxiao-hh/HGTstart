"""Step0/1 must execute bundled MMseqs/HMMER under a minimal batch PATH."""
import contextlib
import io
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import caller_steps as cs


class MMseqsResolutionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.platform = 'mac' if sys.platform == 'darwin' else 'linux'

    def executable(self, path):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('#!/bin/sh\nprintf "a\\ta\\na\\tb\\n" > "${3}_cluster.tsv"\nprintf "%s\\n" "$@" > "${3}.argv"\n')
        path.chmod(0o755)
        return path

    def test_platform_precedes_top_and_path(self):
        platform = self.executable(self.root / 'vendor' / self.platform / 'mmseqs')
        self.executable(self.root / 'vendor/mmseqs')
        with patch.object(cs, 'BASE_DIR', str(self.root)), patch.object(cs.shutil, 'which', return_value='/host/mmseqs') as which:
            self.assertEqual(cs.find_tool('mmseqs'), str(platform))
            which.assert_not_called()

    def test_top_level_compatibility(self):
        top = self.executable(self.root / 'vendor/mmseqs')
        with patch.object(cs, 'BASE_DIR', str(self.root)):
            self.assertEqual(cs.find_tool('mmseqs'), str(top))

    def test_nonexecutable_platform_rejects_host_fallback(self):
        platform = self.executable(self.root / 'vendor' / self.platform / 'mmseqs')
        platform.chmod(0o644)
        with patch.object(cs, 'BASE_DIR', str(self.root)), patch.object(cs.shutil, 'which', return_value='/host/mmseqs'):
            with self.assertRaises(FileNotFoundError):
                cs.find_tool('mmseqs')

    def test_missing_tool_reports_searched_paths(self):
        with patch.object(cs, 'BASE_DIR', str(self.root)), patch.object(cs.shutil, 'which', return_value=None):
            with self.assertRaisesRegex(FileNotFoundError, 'vendor.*mmseqs.*PATH'):
                cs.find_tool('mmseqs')

    def test_global_and_sharded_clustering_execute_platform_binary(self):
        self.executable(self.root / 'vendor' / self.platform / 'mmseqs')
        for sharded in (False, True):
            with self.subTest(sharded=sharded):
                work = self.root / ('sharded' if sharded else 'global')
                (work / 'filesdir').mkdir(parents=True)
                (work / 'filesdir/all.faa').write_text('>a\nMAV\n>b\nMAV\n')
                args = SimpleNamespace(workdir=str(work), qid_file=str(work / 'QID'), th=1,
                                       pj=1, case=494, case_id=1, clust='hog+mmseqs', resume=False,
                                       mmseqs_threshold=0.9)
                with patch.object(cs, 'BASE_DIR', str(self.root)), patch.dict(os.environ, {'PATH': '/usr/bin:/bin'}), contextlib.redirect_stdout(io.StringIO()):
                    if sharded:
                        with patch.object(cs, 'read_qid', return_value=[['a'], ['b']]), patch.object(cs, 'group_by_clust', return_value=([('HOG:1', ['a', 'b'])], {})), patch.object(cs, 'write_members_fasta', side_effect=lambda fd, members, path: Path(path).write_text('>a\nMAV\n>b\nMAV\n')), patch.object(cs, 'cleanup_completed_steps'), patch.object(cs, 'rerun_command', return_value='test'):
                            cs.step0_group(args)
                        prefix = work / 'groups/g0/clust'
                        self.assertEqual((work / '.progress/step0/case1').read_text().splitlines()[0], 'DONE')
                        self.assertEqual((work / 'groups/g0/groups.tsv').read_text(), '0\ta\ta,b\n')
                    else:
                        self.assertEqual(cs._global_mmseqs(args), [('a', ['a', 'b'])])
                        prefix = work / 'groups/global_mmseqs'
                argv = Path(str(prefix) + '.argv').read_text().splitlines()
                self.assertEqual(argv[argv.index('--threads') + 1], '1')
                self.assertEqual(argv[argv.index('--min-seq-id') + 1], '0.9')
                self.assertEqual(argv[argv.index('-c') + 1], '0.9')

    def test_step1_batch_executes_platform_hmmscan_with_one_cpu(self):
        tool = self.root / 'vendor' / self.platform / 'hmmscan'
        tool.parent.mkdir(parents=True)
        tool.write_text('#!/bin/sh\nfor arg in "$@"; do\n if [ "$prev" = "--tblout" ]; then out="$arg"; fi\n prev="$arg"\ndone\nprintf "# valid empty tblout\\n" > "$out"\nprintf "%s\\n" "$@" > "$out.argv"\n')
        tool.chmod(0o755)
        buildhog = self.root / 'blocks/buildhog'
        buildhog.parent.mkdir()
        buildhog.write_text('#!/bin/sh\nexit 0\n')
        buildhog.chmod(0o755)
        work = self.root / 'work'
        (work / 'filesdir').mkdir(parents=True)
        (work / 'groups').mkdir()
        (work / 'groups/g0.fa').write_text('>a\nMAV\n')
        pfam = self.root / 'db/routinedatabase/pfam/Pfam.hmm'
        pfam.parent.mkdir(parents=True)
        pfam.write_text('fixture')
        args = SimpleNamespace(workdir=str(work), qid_file=str(work / 'QID'), db=str(self.root / 'db'),
                               th=1, pj=1, case=494, case_id=1, clust='hog+mmseqs', resume=False)
        with patch.object(cs, 'BASE_DIR', str(self.root)), patch.object(cs, 'BLOCKS', str(buildhog.parent)), patch.dict(os.environ, {'PATH': '/usr/bin:/bin'}), patch.object(cs, 'read_qid', return_value=[['a']]), patch.object(cs, 'group_by_clust', return_value=([('HOG:1', ['a'])], {})), patch.object(cs, 'cleanup_completed_steps'), patch.object(cs, '_record_step1_cleanup'), patch.object(cs, '_cleanup_step1_hmmscan'), patch.object(cs, 'rerun_command', return_value='test'), contextlib.redirect_stdout(io.StringIO()):
            cs.step1_buildhog(args)
        argv = (work / 'groups/hmmscan_case1.tblout.argv').read_text().splitlines()
        self.assertEqual(argv[argv.index('--cpu') + 1], '1')
        self.assertEqual((work / '.progress/step1/case1').read_text().splitlines()[0], 'DONE')


if __name__ == '__main__':
    unittest.main()
