import contextlib
import io
import runpy
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

ROOT = Path(__file__).resolve().parents[1]
BT = runpy.run_path(str(ROOT / 'blocks/buildtree'))


class MMseqsQueryReuseTests(unittest.TestCase):
    def test_round2_workers_share_a_complete_native_target(self):
        from concurrent.futures import ThreadPoolExecutor
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp)/'round2.faa'
            source.write_text('>t\nMDSFKLAGVRWTQYDEHNIPKSLFIVMQNATYEWSDGKDLRTG\n')
            mock_run = Mock(wraps=BT['run'])
            with patch.dict(BT['family_mmseqs_target'].__globals__, run=mock_run):
                with ThreadPoolExecutor(8) as pool:
                    targets = list(pool.map(lambda _: BT['family_mmseqs_target'](str(source), 1), range(8)))
                self.assertEqual(len(set(targets)), 1)
                self.assertEqual(mock_run.call_count, 1)
                self.assertTrue(Path(targets[0]+'.index').exists())

    def test_query_created_once_for_multiple_buckets_and_never_on_shared_resume(self):
        seq = 'MDSFKLAGVRWTQYDEHNIPKSLFIVMQNATYEWSDGKDLRTGLAVCS'
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            root = Path(tmp)
            q = root/'query.fa'
            q.write_text('>Q\n' + seq + '\n')
            names = ['A', 'B', 'C']
            (root/'subdb_list.txt').write_text(''.join(name + '\t1\n' for name in names))
            for i, name in enumerate(names):
                fa = root/('sub_' + name + '.faa')
                fa.write_text(f'>n_{i}@@2\n{seq}\n')
                subprocess.run([BT['find_tool']('mmseqs'), 'createdb', str(fa), str(fa)+'.mmseqs'],
                               capture_output=True, check=True)
            calls = []
            def trace(cmd, *args, **kwargs):
                if cmd[1] == 'createdb':
                    calls.append(cmd[2])
                return BT['run'](cmd, *args, **kwargs)
            with patch.dict(BT['run_mmseqs'].__globals__, run=trace):
                info, _ = BT['search_multi_subdb'](str(q), tmp, str(root/'out'), 'mmseqs', 3, 1e-5)
                self.assertEqual(len(info), 3)
                self.assertEqual(calls, [str(q)])
                for shared in (False, True):
                    calls.clear()
                    dest = str(root/str(shared))
                    BT['search_multi_subdb_batch'](str(q), tmp, dest, 'mmseqs', 3, 1e-5, shared=shared)
                    self.assertEqual(calls, [str(q)])
                calls.clear()
                BT['search_multi_subdb_batch'](str(q), tmp, dest, 'mmseqs', 3, 1e-5, shared=True)
                self.assertEqual(calls, [])
            self.assertFalse(list(root.rglob('.mmseqs-query-*')))
