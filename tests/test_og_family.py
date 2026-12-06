import csv
from pathlib import Path
import sys
import tempfile
import unittest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from lib.ex_global_families import og_family, augment_table, inference_hook

class OGFamilyTests(unittest.TestCase):
    def annotation(self, hog='HOG:E1', ex='EXF30_20261104_000000001', status='assigned'):
        return dict(GeneName='g1',Shortname='p1',HOG=hog,EXFamilyID=ex,EXFamilyStatus=status,EXEvidence='direct_query')
    def fixture(self, root, hog='HOG:E1'):
        p=Path(root)/'HGT_final_info.txt'
        p.write_text('#GeneName\tShortname\tHOG\tEXFamilyID\tFamilyID\tAI(CHE)\tRole\n'+
                     'g1\tp1\t'+hog+'\tEXF30_20261104_000000001\told\t1(100)\tunresolved\n')
        return p
    def read(self,p):
        with p.open() as f:
            r=csv.DictReader(f,delimiter='\t');return r.fieldnames,list(r)
    def test_hog_wins_even_if_ex_exists(self):
        self.assertEqual(og_family(self.annotation()),('HOG:E1','HOG'))
    def test_unique_ex_fallback(self):
        self.assertEqual(og_family(self.annotation('NA')),('EXF30_20261104_000000001','EXF'))
    def test_no_ambiguous_or_unverified_fallback(self):
        for state in ['ambiguous','verified_no_hit','below_threshold','not_configured','missing_evidence']:
            self.assertEqual(og_family(self.annotation('NA',status=state)),('NA','NA'))
    def test_table_compact_and_raw_sources_preserved(self):
        with tempfile.TemporaryDirectory() as td:
            p=self.fixture(td); augment_table(p,[self.annotation()]);fields,rows=self.read(p)
            self.assertEqual(fields.count('OGFamily'),1)
            self.assertFalse({'HOG','EXFamilyID','FamilyID'}&set(fields))
            self.assertEqual(rows[0]['OGFamily'],'HOG:E1');self.assertEqual(rows[0]['AI(CHE)'],'1(100)')
            self.assertEqual(rows[0]['Role'],'unresolved')
            _,sources=self.read(p.parent/'family_evidence/OGFamily_sources.tsv')
            self.assertEqual(sources[0]['EXFamilyID'],'EXF30_20261104_000000001')
            before=p.read_bytes();augment_table(p,[self.annotation()]);self.assertEqual(p.read_bytes(),before)
    def test_ex_fallback_reaches_final_table(self):
        with tempfile.TemporaryDirectory() as td:
            p=self.fixture(td,'NA');augment_table(p,[self.annotation('NA')]);_,rows=self.read(p)
            self.assertEqual(rows[0]['FamilySource'],'EXF');self.assertTrue(rows[0]['OGFamily'].startswith('EXF'))
    def test_conflicting_hog_leaves_original_intact(self):
        with tempfile.TemporaryDirectory() as td:
            p=self.fixture(td);before=p.read_bytes()
            with self.assertRaisesRegex(ValueError,'native HOG'):augment_table(p,[self.annotation('HOG:E2')])
            self.assertEqual(p.read_bytes(),before)
    def test_derived_table_never_overwrites_other_result(self):
        with tempfile.TemporaryDirectory() as td:
            p=self.fixture(td);q=Path(td)/'derived.txt';q.write_text('protected')
            with self.assertRaisesRegex(ValueError,'overwrite'):augment_table(p,[self.annotation()],q)
            self.assertEqual(q.read_text(),'protected')
    def test_missing_or_duplicate_gene_annotations_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            p=self.fixture(td)
            with self.assertRaises(ValueError):augment_table(p,[self.annotation(),self.annotation()])
            with self.assertRaises(KeyError):augment_table(p,[])
    def test_no_ex_registry_still_has_ogfamily_from_query_hog(self):
        with tempfile.TemporaryDirectory() as td:
            p=self.fixture(td)
            (Path(td)/'Query_sequences_id.txt').write_text('n__1@@1\tg1\tp1\tsp\t1\tNA\tHOG:E1\tTARGET\n')
            inference_hook(str(Path(td)/'empty_db'),td,table=p)
            _,rows=self.read(p);self.assertEqual(rows[0]['OGFamily'],'HOG:E1')
            self.assertEqual(rows[0]['EXFamilyStatus'],'not_configured')

if __name__=='__main__':unittest.main()
