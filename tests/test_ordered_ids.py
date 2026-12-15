from pathlib import Path
import io
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import family_flow as flow
import family_id_store as store
import ordered_id_merge as merge


class TestOrderedIDs(unittest.TestCase):
    def test_order_overrides_hardlinks_and_late_primary(self):
        with tempfile.TemporaryDirectory() as wd:
            root = Path(wd)
            scopes = []
            for i in range(130):
                p = root / str(i)
                p.mkdir()
                scopes.append(p)
                (p / merge.PRIMARY).write_text('a\tfirst%d\n' % i)
                (p / merge.EXTRA).write_text('b\textra\nz\tlast%d\nx\taux\n' % i)
            (scopes[-1] / merge.PRIMARY).write_text('b\tprimary\n')
            with patch.object(merge, 'MAX_PREFETCH', 10):
                for threads in (1, 4, 16):
                    flow.merge_database_ids(scopes, root/'result', threads=threads)
                    self.assertEqual((root/'result').read_bytes(), b'a\tfirst0\nb\tprimary\nx\taux\nz\tlast0\n')

    def test_delta_base_once_and_atomic_failure(self):
        with tempfile.TemporaryDirectory() as wd:
            root = Path(wd)
            family = root / 'fam'
            scopes = []
            for i in range(4):
                p = family/'units'/str(i)
                p.mkdir(parents=True)
                scopes.append(p)
                data = b'a\tone\nb\ttwo\n' + (b'c\tthree\n' if i else b'')
                packed, _ = store.encode_unit_delta_bytes(family, data, data + b'z\tlast\n')
                (p / store.UNIT_DELTA_NAME).write_bytes(packed)
            dest = root/'result'
            with patch.object(store, '_load_base_cached', side_effect=AssertionError('unexpected reconstruction')):
                flow.merge_database_ids(scopes, dest, threads=4)
            expected = b'a\tone\nb\ttwo\nc\tthree\nz\tlast\n'
            self.assertEqual(dest.read_bytes(), expected)
            (family/store.BASE_GZ_NAME).write_bytes(b'bad')
            with self.assertRaises(OSError):
                flow.merge_database_ids(scopes, dest, threads=4)
            self.assertEqual(dest.read_bytes(), expected)
            self.assertFalse(list(root.glob('.result.*')))

    def test_subset_first_and_interleaved_families(self):
        with tempfile.TemporaryDirectory() as wd:
            root = Path(wd)
            scopes = []
            for i in range(6):
                fam = root/str(i % 2)
                scope = fam/'units'/str(i)
                scope.mkdir(parents=True)
                scopes.append(scope)
                data = ('k%d\tvalue\n' % (i % 2)).encode()
                store.ensure_family_base(fam, data + b'x\tshared\n')
                primary = data if i < 2 else b'x\tshared\n' + data
                packed, _ = store.encode_unit_delta_bytes(fam, primary, b'j\tother\n' + primary)
                (scope/store.UNIT_DELTA_NAME).write_bytes(packed)
            flow.merge_database_ids(scopes, root/'out', threads=4)
            self.assertEqual((root/'out').read_bytes(), b'k0\tvalue\nk1\tvalue\nx\tshared\nj\tother\n')
