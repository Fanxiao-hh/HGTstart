"""A case searches only necessary batches and cannot reuse changed inputs."""
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
import ex_step2 as ex


class SchedulingTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.work=Path(self.tmp.name)
        (self.work/'qid').write_text('annotations')
        (self.work/'search_db.faa').write_text('>s\nMA\n')
        (self.work/'subdb_list.txt').write_text('Bacteria--Test\t1\n')
        self.args=SimpleNamespace(db='db',workdir=str(self.work),sst='diamond',case_id=379,
                                  qid_file=str(self.work/'qid'),tbt='FastTree')
        self.reps=[dict(gid=i,rep='r%d'%i,members=['r%d'%i],src_hog_gid=i,
                        token='Q%08d'%i,sequence='MA',header='>q',sequence_sha256='test',
                        scandb=str(self.work/'search_db.faa')) for i in range(6191)]

    def invoke(self,gids,run):
        with patch.object(ex,'dataset_signature',return_value={'scheduling_version':2}), \
             patch.object(ex,'representatives',return_value=self.reps):
            return ex.prepare(self.args,[],gids,'files','groups',str(self.work),str(ROOT),
                              'buildtree',run,1)

    def test_one_case_does_not_wait_for_unrelated_batches(self):
        calls=[]
        result=self.invoke(list(range(4799,4811)),lambda cmd,**kw:calls.append(cmd) or 0)
        self.assertEqual(len(calls),1)
        self.assertEqual(set(result),set(range(4799,4811)))
        self.assertTrue(all(Path(folder).name=='batch00018' for folder,token in result.values()))
        query=Path(calls[0][calls[0].index('-q')+1]).read_text()
        self.assertEqual(query.count('>'),256)

    def test_boundary_case_gets_both_complete_batches(self):
        calls=[]
        got=self.invoke([255,256],lambda cmd,**kw:calls.append(cmd) or 0)
        self.assertEqual(len(calls),2);self.assertEqual(set(got),{255,256})

    def test_failed_batch_never_returns_partial_lookup(self):
        with self.assertRaisesRegex(RuntimeError,'no tree may consume partial hits'):
            self.invoke([0],lambda *a,**kw:1)

    def test_changed_tree_parameters_still_rejected(self):
        self.invoke([0],lambda *a,**kw:0)
        self.args.tbt='iqtree'
        with self.assertRaisesRegex(RuntimeError,'parameters changed'):
            self.invoke([0],lambda *a,**kw:self.fail('must reject before search'))

    def test_old_shared_cache_is_not_silently_adopted(self):
        self.invoke([0],lambda *a,**kw:0)
        p=self.work/'.step2_inputs.json';old=json.loads(p.read_text())
        old['fingerprint']='old-unsafe-shared-run';old['database']['scheduling_version']=1
        p.write_text(json.dumps(old))
        with self.assertRaisesRegex(RuntimeError,'fresh workdir'):
            self.invoke([0],lambda *a,**kw:self.fail('legacy cache must not be consumed'))


if __name__=='__main__':unittest.main()
