import gzip, hashlib, json, os, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from lib import subdb_sequences as s, intron_sequences as intron, reference_sequences as refs
from lib.reference_comparison import registered_sequences
class PrimaryTests(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name);self.db=self.root/'db';self.bucket=self.db/'subdb/Bacteria--Test/hog';self.bucket.mkdir(parents=True)
  self.name='Bacteria--Test--Genus_species.XP_12.1@@42';self.nid='n_123@@42'
  self.add('HOG:1',self.nid,self.name,'MA','ATGGCT')
  self.env=patch.dict(os.environ,{},clear=False);self.env.start();os.environ.pop('HGTSTART_REFERENCE_REGISTRY',None)
 def tearDown(self):self.env.stop();self.tmp.cleanup()
 def add(self,fam,nid,name,pep,dna):
  for ext,txt in [('annot',nid+'\t'+name+'\tdesc\t'+fam+'\n'),('fasta','>'+nid+'\n'+pep+'\n'),('cds','>'+nid+'\n'+dna+'\n')]:
   (self.bucket/(fam+'.'+ext)).write_text(txt)
 def test_primary_pair_and_index_contains_no_sequences(self):
  r=s.lookup(self.db,[self.name])[self.name];self.assertEqual(r['cds'],'ATGGCT');self.assertEqual(r['nid'],self.nid)
  import sqlite3
  p=next((self.db/'idx/subdb_lookup').glob('*.sqlite'));c=sqlite3.connect(p)
  self.assertEqual([x[1] for x in c.execute('pragma table_info(records)')],['accession','taxid','nid','name','path','sha']);c.close()
 def test_wrong_accession_same_taxid_never_substituted(self):
  self.assertEqual(s.lookup(self.db,[self.name.replace('XP_12','XP_99')]),{})
 def test_exact_accession_version_and_taxid(self):
  for name in [self.name.replace('12.1','12.2'),self.name.replace('@@42','@@43')]:self.assertEqual(s.lookup(self.db,[name]),{})
 def test_collision_suffix_resolves_exact_source_nid(self):
  self.add('HOG:2','n_124@@42',self.name,'MG','ATGGGT')
  tagged=self.name.replace('@@','__ref_n_123@@');self.assertEqual(s.lookup(self.db,[tagged])[tagged]['protein'],'MA')
  with self.assertRaisesRegex(ValueError,'Ambiguous'):s.lookup(self.db,[self.name])
 def test_duplicates_same_pair_not_ambiguity(self):
  self.add('HOG:2',self.nid,self.name,'MA','ATGGCT');self.assertEqual(len(s.lookup(self.db,[self.name])),1)
 def test_same_protein_different_cds_rejected(self):
  self.add('HOG:2','n_124@@42',self.name,'MA','ATGGCC')
  with self.assertRaisesRegex(ValueError,'Ambiguous'):s.lookup(self.db,[self.name])
 def test_stale_annotation_is_error(self):
  s.lookup(self.db,[self.name]);p=self.bucket/'HOG:1.annot';p.write_text(p.read_text().replace('desc','changed'))
  with self.assertRaisesRegex(ValueError,'Stale'):s.lookup(self.db,[self.name])
 def test_translation_mismatch_not_used_as_valid_cds(self):
  (self.bucket/'HOG:1.cds').write_text('>'+self.nid+'\nATGGGT\n');r=s.lookup(self.db,[self.name])[self.name]
  self.assertEqual(r['cds'],'');self.assertEqual(r['cds_status'],'protein_cds_mismatch')
 def test_prepare_one_cpu_no_reference_directory(self):
  info=self.root/'info';info.write_text('Shortname\tMSMH_OUT\nq\t'+self.name+'\n');work=self.root/'work'
  r=refs.prepare(info,self.db,work,threads=1);self.assertIn(self.name,r)
  self.assertEqual(registered_sequences(self.db,[self.name])[self.name]['protein'],'MA')
  self.assertEqual(registered_sequences(self.db,[self.name.replace('12.1','99.1')]),{})
 def test_selected_but_unresolved_record_is_error_not_na(self):
  info=self.root/'info';info.write_text('Shortname\tMSMH_OUT\nq\t'+self.name.replace('12.1','99.1')+'\n')
  with self.assertRaisesRegex(ValueError,'Selected MMSH'):refs.prepare(info,self.db,self.root/'work',threads=1)
 def test_legacy_registry_cannot_restore_pruned_record(self):
  reg=self.root/'registry';reg.write_text(json.dumps({'source_subdb':'/no/such/fat','records':'not-read'}));os.environ['HGTSTART_REFERENCE_REGISTRY']=str(reg)
  self.assertEqual(registered_sequences(self.db,[self.name]),{})
 def intron_db(self):
  p=self.db/'intron';p.mkdir()
  for name,text in [('nid2geneid.tsv.gz','nid\tgeneid\nn_123\tXP_12.1\nn_124\tXP_12.1\nn_125\tXP_99.1\n'),('intron.fa.gz','>intron-XP_12.1-1\nGTAC\nCAG\n>intron-XP_12.1-2\nGTGGAG\n>intron-XP_99.1-1\nGTAAAG\n')]:
   with gzip.open(p/name,'wt') as f:f.write(text)
 def test_introns_direct_accession_without_reference_or_main(self):
  self.intron_db();r=intron.lookup(self.db,[self.name]);self.assertEqual(r[self.name],['GTACCAG','GTGGAG'])
 def test_introns_one_gene_multiple_nids_and_multiline(self):
  self.intron_db();r=intron.lookup(self.db,['n_123','n_124']);self.assertEqual(r['n_123'],r['n_124']);self.assertEqual(len(r['n_123']),2)
 def test_partial_introns_raise(self):
  (self.db/'intron').mkdir()
  with self.assertRaises(FileNotFoundError):intron.lookup(self.db,[self.name])
if __name__=='__main__':unittest.main()
