import sys,tempfile,os,importlib.machinery,importlib.util
from pathlib import Path
from unittest import TestCase,main
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'lib'))
import search_cases as sc
def block(name):
 loader=importlib.machinery.SourceFileLoader('test_block_'+name,str(ROOT/'blocks'/name));spec=importlib.util.spec_from_loader(loader.name,loader);m=importlib.util.module_from_spec(spec);loader.exec_module(m);return m

class PortableSearchTest(TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.r=Path(self.tmp.name)

 def test_pfam_uses_cases_and_preserves_empty_result(self):
  m=block('compare');hmm=self.r/'Pfam.hmm';hmm.write_text('mock')
  def search(query,out,cmd,dbs,threads,kind):
   self.assertEqual(threads,1);self.assertEqual(cmd[cmd.index('--cpu')+1],'1');self.assertEqual(len(dbs),5);Path(out).write_text('');return True
  with patch.dict(os.environ,{'HGTSTART_SEARCH_CASES':'configured'}),patch.object(m,'_find_hmmscan',return_value='/vendor/hmmscan'),patch.object(sc,'run',side_effect=search):
   result=m.pfam_domains({'p':'MAA'},['p'],str(hmm),str(self.r),1)
  self.assertEqual(result,{'p':[0,set()]})

 def test_intron_blast_cases_error_propagates(self):
  m=block('intron')
  with patch.dict(os.environ,{'HGTSTART_SEARCH_CASES':'configured'}),patch.object(m,'_ensure_blastn',return_value=('makeblastdb','blastn')),patch.object(sc,'blast_database',return_value=(self.r/'db',[])),patch.object(sc,'run',side_effect=RuntimeError('search failed')):
   with self.assertRaisesRegex(RuntimeError,'search failed'):m._run_blast('q','d',str(self.r/'out'),1)

if __name__=='__main__':main()

class RealPortableSearchTest(TestCase):
 def test_real_process_cases_zero_hit_reuse_and_corruption_gate(self):
  import shutil,json
  import flanking_cases as fc
  with tempfile.TemporaryDirectory(prefix='portable cases ') as temp:
   root=Path(temp);lib=root/'lib';lib.mkdir();vendor=root/'vendor'/('mac' if sys.platform=='darwin' else 'linux');vendor.mkdir(parents=True)
   for name in ('case_pipeline.py','flanking_cases.py','search_cases.py','vendor_tools.py'):shutil.copy2(ROOT/'lib'/name,lib/name)
   tool=vendor/'diamond';tool.write_text('#!'+sys.executable+'\nimport sys\nfrom pathlib import Path\nq=Path(sys.argv[1]);out=Path(sys.argv[2]);ids=[l[1:] for l in q.read_text().splitlines() if l.startswith(\">\")];out.write_text(\"\".join(i+\"\\thit\\n\" for i in ids if i!=\"zero\"))\n');tool.chmod(0o755)
   query=root/'q.fa';query.write_text('>positive\nMAAA\n>zero\nMCCC\n');db=root/'db';db.write_text('database');out=root/'out.tsv'
   config=json.dumps(dict(executor='local',threads=1,allocated_slots=3,max_slots=2,jobs=2,cases=2,poll_seconds=.02))
   with patch.object(sc,'ROOT',root),patch.object(sc,'__file__',str(lib/'search_cases.py')),patch.dict(os.environ,{'HGTSTART_SEARCH_CASES':config}):
    self.assertTrue(sc.run(query,out,[str(tool),'{query}','{output}'],[db],1,'test'))
    self.assertEqual(out.read_text(),'positive\thit\n');receipts=sorted(root.glob('.search_cases/test/*/case*.result.json'));self.assertEqual(len(receipts),2)
    before={str(p):p.read_bytes() for p in receipts};self.assertTrue(sc.run(query,out,[str(tool),'{query}','{output}'],[db],1,'test'));self.assertEqual(before,{str(p):p.read_bytes() for p in receipts})
    record=json.loads(receipts[0].read_text());Path(record['output']['path']).write_text('corrupt')
    with self.assertRaises(ValueError):sc.run(query,out,[str(tool),'{query}','{output}'],[db],1,'test')
