import csv
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
import early_prefilter as gate


class BalancedTests(unittest.TestCase):
    def test_strains_species_skip_and_unmapped(self):
        parent = dict(a='i', strain='a', b='i', c='o', d='o', e='o', i='1', o='1',
                      host='i', unplaced='o')
        rank = {t:'species' for t in ('a','b','c','d','e','host')}
        bits = dict(a=[100,90], strain=[110], b=[50], c=[120], d=[60], e=[20],
                    host=[999], unplaced=[3])
        ev = {t:[1e-10]*len(scores) for t,scores in bits.items()}
        r = gate.pf['compute_query']('q',bits,ev,ev,'i',parent,rank,{},(0,-1,0),skip_taxid='host')
        self.assertEqual((r['IN_SPECIES'],r['OUT_SPECIES'],r['UNMAPPED_TAXIDS']), (2,3,1))
        self.assertEqual(r['DELTA_1'], r['hU'])
        for n in (3,5,10):
            self.assertEqual(r['M_'+str(n)], 2)
            self.assertEqual(r['DELTA_'+str(n)], 10)

    def test_report_pads_legacy_rows(self):
        with tempfile.TemporaryDirectory() as td:
            rec=dict(query='q',decision='pass',levels=[dict(passed=True,hU=12,
                       result=['old']*17,annotation=['old']*11)])
            gate.report([rec],td,'run')
            for table in Path(td).iterdir():
                with table.open() as f:
                    header,row=list(csv.reader(f,delimiter='\t'))
                self.assertEqual(len(header),len(row))
                self.assertEqual(dict(zip(header,row))['DELTA_3'],'NA')
