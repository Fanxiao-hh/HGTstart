#!/usr/bin/env python3
"""Regression tests for dev19.11.6 (#445 pfam_ga.tsv cache + exact_sig alignment & #439 strict evalue cutoff)."""
from argparse import Namespace
from importlib.machinery import SourceFileLoader
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))

import family_flow as flow


def _load_block(mod_name: str, rel_path: str):
    return SourceFileLoader(mod_name, str(ROOT / rel_path)).load_module()


class TestPfamGaCacheFixDev19116(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_1_ga_table_cached_once_and_typed_family_uses_idx_pfam_ga_tsv(self):
        bh_mod = _load_block('bh_19116', 'blocks/buildhog')
        db = self.base / 'db'
        (db / 'idx').mkdir(parents=True)
        (db / 'routinedatabase/pfam').mkdir(parents=True)
        # Put a poisoned sentinel in Pfam.hmm so opening it would fail!
        pfam_hmm = db / 'routinedatabase/pfam/Pfam.hmm'
        pfam_hmm.write_text('HMMER3/f POISON\n')
        ga_tsv = db / 'idx/pfam_ga.tsv'
        ga_tsv.write_text('PF00005.1\t25.0\nPF08402.1\t50.0\n')

        tbl = self.base / 'ortho-0.tbl'
        # PF00005.1 has dom_score 79.0 >= GA 25.0 (KEEP)
        # PF08402.1 has dom_score 30.0 < GA 50.0 (MUST BE DROPPED BY GA!)
        tbl.write_text(
            'ABC_tran PF00005.1 q1@@10 - 1e-20 80.0 0.0 1e-20 79.0 0.0\n'
            'TOBE_2 PF08402.1 q1@@10 - 1e-10 31.0 0.0 1e-10 30.0 0.0\n'
        )

        # Verify _GA_TABLE_CACHE reads ga_tsv ONLY ONCE across 100 calls
        bh_mod._GA_TABLE_CACHE.clear()
        orig_open = open
        ga_opens = []

        def _counting_open(file, *a, **kw):
            if str(file).endswith('pfam_ga.tsv'):
                ga_opens.append(str(file))
            if str(file).endswith('Pfam.hmm'):
                raise AssertionError('Pfam.hmm must NEVER be opened as ga_table!')
            return orig_open(file, *a, **kw)

        with patch('builtins.open', side_effect=_counting_open):
            for _ in range(100):
                res = bh_mod.parse_pf_pool(str(tbl), {'q1@@10'}, str(ga_tsv))
            self.assertEqual(res, ['PF00005.1--ABC_tran'])
            self.assertEqual(len(ga_opens), 1)

            # Also verify flow._parse_pf_pool_tbl with ga_table=idx/pfam_ga.tsv drops PF08402.1 identically!
            flow._BH_MOD_CACHE = bh_mod
            pf_tuple = flow._parse_pf_pool_tbl(tbl, reps=['q1@@10'], ga_table=str(ga_tsv))
            self.assertEqual(pf_tuple, ('PF00005.1--ABC_tran',))

    def test_2_strict_evalue_cutoff_excludes_borderline_1_002e_minus_5(self):
        bt_mod = _load_block('bt_19116', 'blocks/buildtree')
        subdb = self.base / 'subdb'
        subdb.mkdir()
        (subdb / 'subdb_list.txt').write_text('B1\t10\n')
        (subdb / 'nid_to_bucket.tsv').write_text('n_1@@10\tB1\nn_2@@10\tB1\n')
        (subdb / 'merged_subdb.json').write_text(
            '{"schema":1,"engine":"diamond","total_letters":200,"buckets":[["B1",10,100]]}'
        )
        q = self.base / 'q.faa'
        q.write_text('>q@@1\nMKKLLVLGAVLL\n')
        pre = self.base / 'pre.tsv'
        # ratio = 100 / 200 = 0.5:
        # n_1: 2.00e-05 * 0.5 = 1.00e-05 <= 1e-5 (KEEP)
        # n_2: 2.004e-05 * 0.5 = 1.002e-05 > 1e-5 (STRICTLY EXCLUDE!)
        pre.write_text(
            'q@@1\t50\tn_1@@10\t50\t80.0\t50\t2.00e-05\t40.0\n'
            'q@@1\t50\tn_2@@10\t50\t75.0\t50\t2.004e-05\t37.4\n'
        )
        info_lines, nid2b = bt_mod.search_multi_subdb(
            str(q), str(subdb), str(self.base / 'base'),
            'diamond', 1, 1e-5, all_hits=True, precomputed_merged_tsv=str(pre),
        )
        self.assertEqual(len(info_lines), 1)
        self.assertIn('n_1@@10', info_lines[0])
        self.assertEqual(nid2b, {'n_1@@10': 'B1'})


if __name__ == '__main__':
    unittest.main(verbosity=2)
