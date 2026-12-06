import gzip
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import round1_pool


class Round1PoolTests(unittest.TestCase):
    def test_order_dedup_and_one_scan_per_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main = root / 'main.gz'
            with gzip.open(main, 'wt') as out:
                out.write('>b full header\nB\nB\n>a first\nAA\n>a second\nZZ\n')
            (root / 'sub_1.faa').write_text('>y first\nYY\n>x\nBB\n>y duplicate\nQQ\n>z\nZZ')
            (root / 'sub_2.faa').write_text('>s\nSS\n')
            vog = root / 'vog.faa'
            vog.write_text('>v\nVV\n>w\nWW')
            reps = [
                ('q0', ['a', 'missing'], {}, ['s', 'z', 'x', 'y', 'ignored'],
                 {'s': '2', 'z': '1', 'x': '1', 'y': '1', 'ignored': 'absent'},
                 ['v'], str(main), tmp, str(vog)),
                ('q1', ['b'], {}, ['x'], {'x': '1'}, ['w', 'v'], str(main), tmp, str(vog)),
            ]
            for threads in (1, 8):
                with patch.object(round1_pool, 'read_selected_fasta',
                                  wraps=round1_pool.read_selected_fasta) as scan:
                    result = round1_pool.collect_pool(reps, str(root / 'pool'), threads)
                self.assertEqual(Counter(c.args[0] for c in scan.call_args_list),
                                 {str(root / p): 1 for p in ('main.gz', 'sub_1.faa', 'sub_2.faa', 'vog.faa')})
                self.assertEqual(result, (7, {'hmm': 1, 'ex': 4, 'vog': 2}))
                self.assertEqual((root / 'pool').read_text(),
                                 '>a first\nAA\n>s\nSS\n>y first\nYY\n>x\nBB\n>z\nZZ\n>v\nVV\n>w\nWW\n')

    def test_empty_pool_does_not_open_sources(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'empty'
            result = round1_pool.collect_pool([('q', [], {}, [], {}, [], '', '', '')], out, 24)
            self.assertEqual(result, (0, {'hmm': 0, 'ex': 0, 'vog': 0}))
            self.assertEqual(out.read_bytes(), b'')

    def test_missing_required_source_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            missing = str(Path(tmp) / 'missing')
            with self.assertRaises(FileNotFoundError):
                round1_pool.collect_pool([('q', ['x'], {}, [], {}, [], missing, '', '')],
                                         str(Path(tmp) / 'out'), 1)
