"""Check real DIAMOND output and the native processes behind eight worker slots."""
from contextlib import redirect_stdout
import io
from pathlib import Path
import runpy
import subprocess
import tempfile
import threading
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
BT = runpy.run_path(str(ROOT/'blocks/buildtree'))


class BucketWorkerBudget(unittest.TestCase):
    def test_eight_native_single_thread_searches_match_serial(self):
        sequence = 'MDSFKLAGVRWTQYDEHNIPKSLFIVMQNATYEWSDGKDLRTGLAVCS'
        diamond = BT['find_tool']('diamond')
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            root = Path(tmp)
            q = root/'query.fa'
            q.write_text('>Q\n' + sequence + '\n')
            names = list('ABCDEFGH')
            (root/'subdb_list.txt').write_text(''.join(f'{n}\t1\n' for n in names))
            for i, n in enumerate(names):
                fa = root/f'sub_{n}.faa'
                fa.write_text(f'>n_{i}@@2\n{sequence}\n')
                subprocess.run([diamond, 'makedb', '--in', str(fa), '-d', str(fa)+'.dmnd',
                                '--threads', '1'], check=True, capture_output=True)
            paths = []
            for slots in (1, 8):
                base = root/f'out{slots}'
                lock = threading.Lock()
                boundary = threading.Barrier(slots, timeout=30)
                commands = []
                def traced(cmd, **kwargs):
                    self.assertEqual(cmd[1], 'blastp')
                    self.assertEqual(cmd[cmd.index('-p') + 1], '1')
                    with lock:
                        commands.append(cmd)
                    boundary.wait()
                    return BT['run'](cmd, **kwargs)
                with patch.dict(BT['run_diamond'].__globals__, run=traced):
                    hits, _ = BT['search_multi_subdb'](str(q), str(root), str(base), 'diamond', slots, 1e-5)
                self.assertEqual(len(hits), 8)
                self.assertEqual(len(commands), 8)
                paths.append([(root/f'{base.name}.search.{n}.tsv').read_bytes() for n in names])
            self.assertEqual(paths[0], paths[1])
