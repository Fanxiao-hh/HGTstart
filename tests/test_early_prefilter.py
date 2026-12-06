import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
import early_prefilter as gate
import caller_steps as cs

P = {'12':'11','11':'10','13':'10','10':'5','5':'3','14':'3','3':'2','2':'1','1':'1'}
R = {'12':'strain','11':'species','13':'species','14':'species','10':'family','5':'phylum','3':'kingdom','2':'superkingdom'}
TAX = P,R,{t:t for t in P}


class EarlyGateTests(unittest.TestCase):
    def test_missing_genus_phylum_cap_and_domain(self):
        levels = gate.pf['lineage_levels']
        self.assertEqual(levels('12','phylum',P,R),[('11','10'),('10','5')])
        self.assertEqual(levels('12','superkingdom',P,R)[-1],('3','2'))
        self.assertEqual(gate.pf['survey_levels']('12','phylum',P,R,'5',0),[('','5')])

    def test_gate_deduplicates_subject_not_taxon_and_protects_missing_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/'hmm'
            e = Path(tmp)/'ex'
            def call():
                return gate.evaluate('q',[p,e],'12',TAX,(60,10,80),'phylum','10',-1)
            def hit(n,b,ev):
                return f'>{n}\n Score = {b} bits (1),  Expect = {ev},\n'
            self.assertEqual(call()['decision'],'unresolved')
            p.write_text(hit('n_1@@13',200,'1e-55'))
            e.write_text(hit('test.n_1@@13',200,'1e-40')+hit('n_2@@14',30,'1e-8'))
            self.assertEqual(call()['subjects'],2)
            self.assertEqual(call()['decision'],'reject')
            e.write_text(hit('n_3@@14',500,'1e-145'))
            p.write_text('')
            self.assertEqual(call()['decision'],'unresolved')
            self.assertEqual(call()['levels'][0]['balanced']['SPECIES_EVIDENCE'], 'out_only')
            e.write_text('')
            self.assertEqual(call()['decision'],'unresolved')
            e.write_text('>n_9@@14\n')
            self.assertEqual(call()['decision'],'unresolved')

    def test_mixed_pool_routes_by_representative(self):
        import json
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)/'round2'
            d.mkdir()
            (d/'early-gates.json').write_text(json.dumps({'no':{'query':'no','decision':'reject'},
                                                          'yes':{'query':'yes','decision':'pass'}}))
            (d/'round2.faa').write_text('>subject\nMA\n')
            (d/'round2.faa.dmnd').touch()
            self.assertEqual(cs._round2_input(tmp,0,'no')['mode'],'rejected')
            self.assertEqual(cs._round2_input(tmp,0,'yes')['mode'],'database')
