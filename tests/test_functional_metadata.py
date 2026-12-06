import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from lib.functional_metadata import enrich_table,sequence_sha,main_description

class MetadataTests(unittest.TestCase):
    def setup_data(self,root):
        root=Path(root);db=root/'db';db.mkdir();table=root/'HGT_final_info.txt'
        name='Viridiplantae--Streptophyta--Species.XP_1.1@@123'
        table.write_text('#GeneName\tShortname\tOGFamily\tKO\tAI(CHE)\n'+name+'\tXP_1.1\tHOG:E1\tNA\t1(100)\n')
        record=dict(protein_sha256=sequence_sha('MKL'),Description='protein description',DescriptionSource='NCBI_exact_protein',DescriptionEvidence='https://www.ncbi.nlm.nih.gov/protein/XP_1.1',KO='K00001',KOSource='NCBI_GeneID_KEGG',KOStatus='direct_gene_mapping',KOEvidence='https://www.kegg.jp/entry/x:1')
        raw=json.dumps({'queries':{name:record}}).encode();(db/'records.json').write_bytes(raw)
        (db/'functional_metadata_registry.json').write_text(json.dumps(dict(schema=1,records='records.json',records_sha256=hashlib.sha256(raw).hexdigest())))
        return db,table,name
    def read(self,p):
        with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
    def test_verified_registry_enrichment_preserves_metrics(self):
        with tempfile.TemporaryDirectory() as td:
            db,p,n=self.setup_data(td);r=enrich_table(db,td,p,threads=2,sequences={n:'MKL'})
            row=self.read(p)[0];self.assertEqual(row['KO'],'K00001');self.assertEqual(row['AI(CHE)'],'1(100)');self.assertEqual(r['descriptions'],1)
    def test_sequence_mismatch_cannot_borrow_description_or_ko(self):
        with tempfile.TemporaryDirectory() as td:
            db,p,n=self.setup_data(td);enrich_table(db,td,p,sequences={n:'MKK'});r=self.read(p)[0]
            self.assertEqual(r['KO'],'NA');self.assertEqual(r['Description'],'NA')
    def test_corrupt_registry_is_error_and_does_not_change_table(self):
        with tempfile.TemporaryDirectory() as td:
            db,p,n=self.setup_data(td);before=p.read_bytes();(db/'records.json').write_text('{}')
            with self.assertRaisesRegex(ValueError,'SHA'):enrich_table(db,td,p,sequences={n:'MKL'})
            self.assertEqual(p.read_bytes(),before)
    def test_exact_database_description_beats_registry_and_same_hog_is_not_enough(self):
        with tempfile.TemporaryDirectory() as td:
            db,p,n=self.setup_data(td);hog=db/'subdb/Archaeplastida.Viridiplantae--Streptophyta/hog';hog.mkdir(parents=True)
            (hog/'HOG:E1.annot').write_text('n_1\tArchaeplastida.'+n+'\tprimary description\tHOG:E1\n'+'n_2\tViridiplantae--Streptophyta--Other.XP_2.1@@999\tborrowed description\tHOG:E1\n')
            (hog/'HOG:E1.fasta').write_text('>n_1\nMKL\n>n_2\nMKK\n')
            enrich_table(db,td,p,sequences={n:'MKL'});r=self.read(p)[0];self.assertEqual(r['Description'],'primary description')
            self.assertIsNone(main_description(db,r,'MKK',[hog.parent]))
    def test_query_source_fasta_is_resolved_once(self):
        with tempfile.TemporaryDirectory() as td:
            db,p,n=self.setup_data(td);fa=Path(td)/'input.fa';fa.write_text('>XP_1.1\nMKL\n')
            (Path(td)/'Query_sequences_id.txt').write_text('n_1\t'+n+'\tXP_1.1\t'+str(fa)+'\t123\tNA\tHOG:E1\tTARGET\n')
            enrich_table(db,td,p);self.assertEqual(self.read(p)[0]['KO'],'K00001')
    def test_conflicting_existing_ko_is_not_overwritten(self):
        with tempfile.TemporaryDirectory() as td:
            db,p,n=self.setup_data(td);p.write_text(p.read_text().replace('\tNA\t1(100)','\tK00002\t1(100)'));before=p.read_bytes()
            with self.assertRaisesRegex(ValueError,'Conflicting'):enrich_table(db,td,p,sequences={n:'MKL'})
            self.assertEqual(p.read_bytes(),before)

if __name__=='__main__':unittest.main()
