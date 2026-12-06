import hashlib
import json
from pathlib import Path
import runpy
import sqlite3
import sys
import tempfile
from types import SimpleNamespace
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
import ex_families as ex
import ex_search
import caller_steps as cs


class FamilyTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)
        self.db=self.root/'db';self.work=self.root/'work';self.bucket='Bacteria--Test'
        for p in ('search/subdb','recovered/subdb','exclude/subdb','mapping'):(self.db/p).mkdir(parents=True)
        (self.work/'filesdir').mkdir(parents=True)
        (self.db/'ex_family_manifest.json').write_text(json.dumps(dict(schema=1,status='ready',database_id='test',nid_namespace='900',search_view='search/subdb')))
        (self.db/'ex_search_manifest.json').write_text(json.dumps(dict(schema=1,status='ready',database_id='test',route_id='route-test')))
        (self.db/'ex_profile_manifest.json').write_text(json.dumps(dict(schema=1,status='ready',database_id='test',profile_route_id='profile-test',classifier='mmseqs_profile_s6',mmseqs_dbtype=2,mmseqs_profile_db='profiles')))
        (self.db/'search/subdb/subdb_list.txt').write_text(self.bucket+'\t3\n')
        self.nids=['n_9001@@2','n_9002@@2','n_9003@@2']
        self.seqs=['MALW','MALY','MALF']
        self.faa=self.db/'search/subdb'/('sub_'+self.bucket+'.faa')
        with sqlite3.connect(self.db/'mapping'/(self.bucket+'.sqlite')) as con,self.faa.open('wb') as f:
            con.execute('CREATE TABLE records(nid TEXT PRIMARY KEY,family INTEGER,taxid TEXT,original_header TEXT,sha256 TEXT,offset INTEGER,length INTEGER,source_key INTEGER UNIQUE)')
            for nid,seq,fam in zip(self.nids,self.seqs,[1,2,0]):
                data=('>'+nid+'\n'+seq+'\n').encode();off=f.tell();f.write(data)
                con.execute('INSERT INTO records VALUES(?,?,?,?,?,?,?,?)',(nid,fam,'2','Bacteria--Test--Species.n_1@@2',hashlib.sha256(seq.encode()).hexdigest(),off,len(data),self.nids.index(nid)))
        (self.work/'filesdir/all.faa').write_text('>query\nMALW\n')
        (self.work/'filesdir/query').write_text('>query original\nMALW\n')
        self.args=SimpleNamespace(db=str(self.db),workdir=str(self.work),sst='diamond',th=2,pj=1)

    def tearDown(self):self.tmp.cleanup()

    def mock_search(self,cmd,tied=False):
        root=Path(cmd[cmd.index('--out')+1]);root.mkdir(parents=True,exist_ok=True)
        query=Path(cmd[cmd.index('--query')+1])
        queries=[h.decode().split()[0] for h,s in ex.fasta_records(query)]
        if '--gate-json' not in cmd:
            (root/'gate').mkdir(exist_ok=True)
            labels=['EXF000000001','EXF000000002'] if tied else ['EXF000000001']
            data={q:dict(family='NA' if tied else labels[0],families=[1,2] if tied else [1],
                        tied_best_families=labels,family_hit_counts={x:1 for x in labels}) for q in queries}
            (root/'gate/gate_families.json').write_text(json.dumps(dict(queries=data)))
        if '--gate-only' not in cmd:
            for q in queries:
                (root/q).mkdir()
                (root/q/(self.bucket+'.tsv')).write_text(q+'\t4\t'+self.nids[0]+'\t4\t90\t4\t1e-8\t80\n')


    def test_unique_source_records_and_indexed_extraction(self):
        got,names=ex.extract_indexed(self.db/'search/subdb',self.bucket,self.nids)
        self.assertEqual(list(got.values()),self.seqs)
        self.assertEqual(len(set(names.values())),3)
        with self.faa.open('r+b') as f:f.seek(14);f.write(b'X')
        with self.assertRaises(ValueError):ex.extract_indexed(self.db/'search/subdb',self.bucket,self.nids)

    def test_cache_family_annotation_and_stale_parameters(self):
        calls=[]
        def run(cmd):
            calls.append(cmd);self.mock_search(cmd)
        row=['query','d','g','f','g','SINGLESEQ','NA','NA','NA','TARGET']
        ex.annotate(self.args,run,'buildtree',[row]);ex.annotate(self.args,run,'buildtree',[row])
        self.assertEqual(len(calls),1);self.assertEqual(row[10],'EXF000000001')
        self.assertTrue(ex.valid_cache(self.args))
        # EX-family annotations are retained for the retired experiment, but
        # the active workflow groups by native HOG only (README EX execution).
        self.assertEqual(cs.group_by_hog([row]),[('__nohog__:query',['query'])])
        row[6]='HOG:E1';self.assertEqual(cs.group_by_hog([row]),[('HOG:E1',['query'])])
        self.args.sst='mmseqs';self.assertFalse(ex.valid_cache(self.args))
        with self.assertRaises(RuntimeError):ex.cached_args(self.args,self.work/'filesdir/query')

    def test_incomplete_cache_rejected(self):
        with self.assertRaises(RuntimeError):ex.annotate(self.args,lambda cmd:None,'buildtree',[['query']])
        self.assertFalse(ex.valid_cache(self.args))

    def test_no_hit_and_ambiguous_family(self):
        def run(cmd):self.mock_search(cmd,tied=True)
        rows=[['query']+['NA']*9];ex.annotate(self.args,run,'buildtree',rows)
        self.assertEqual(rows[0][10],'NA')

    def test_case100_disjoint_query_search(self):
        self.args.case=100
        (self.work/'filesdir/all.faa').write_text('>query\nMALW\n>q2\nMALY\n>q3\nMALF\n')
        rows=[[q]+['NA']*9 for q in ('query','q2','q3')];calls=[]
        def run(cmd):calls.append(cmd);self.mock_search(cmd)
        ex.annotate(self.args,run,'buildtree',rows)
        self.assertEqual(len(calls),1);self.assertIn('--gate-only',calls[0])
        plan=json.loads((ex.cache_path(self.args)/'shard_plan.json').read_text())
        self.assertEqual(len(plan['shards']),100)
        self.assertEqual([q for p in plan['shards'] for q in p['queries']],['query','q2','q3'])
        self.assertFalse(ex.valid_cache(self.args))
        for i in range(1,101):
            self.args.case_id=i;ex.run_case(self.args,run,'buildtree')
        self.assertEqual(len(calls),4) # three nonempty query cases plus one global s6 gate
        self.assertTrue(ex.valid_cache(self.args))
        self.args.case_id=1;ex.run_case(self.args,run,'buildtree');self.assertEqual(len(calls),4)
        (ex.cache_path(self.args)/'q2'/(self.bucket+'.tsv')).unlink()
        self.assertFalse(ex.valid_cache(self.args))

    def test_numeric_family_expansion_and_sha_extraction(self):
        with sqlite3.connect(self.db/'mapping'/(self.bucket+'.sqlite')) as con:
            self.assertEqual(ex_search.family_members(con,{1,2,3}),{1:{0},2:{1},3:set()})
            keys,nids=ex_search.extract_candidates(con,self.faa,{0,2},self.root/'subset.faa')
            self.assertEqual(keys,[0,2]);self.assertEqual(set(nids),{self.nids[0],self.nids[2]})
        self.assertEqual(ex_search.PARAMETERS['recovered_s'],6)
        self.assertEqual(ex_search.PARAMETERS['residual_max_seqs'],200000)

    def test_batch_zero_hits_and_missing_index(self):
        bt=runpy.run_path(str(ROOT/'blocks/buildtree'))
        fn=bt['search_multi_subdb_batch'];g=fn.__globals__
        g['run_diamond']=lambda q,d,o,t,k,e:Path(o).write_text('')
        with self.assertRaises(FileNotFoundError):fn(str(self.work/'filesdir/all.faa'),str(self.db/'search/subdb'),str(self.root/'cache'),'diamond',2,1e-5)
        Path(str(self.faa)+'.dmnd').touch()
        fn(str(self.work/'filesdir/all.faa'),str(self.db/'search/subdb'),str(self.root/'cache'),'diamond',2,1e-5)
        self.assertEqual(bt['ex_batch'].query_path(self.root/'cache',self.bucket,'query').read_text(),'')

    def test_residual_saturation_does_not_restore_whole_bucket(self):
        selected,capped=ex_search.residual_candidates([(1,'90','0'),(3,'30','0')],[10,20,30,40,50],2)
        self.assertEqual(selected,{20,40});self.assertTrue(capped)
        selected,capped=ex_search.residual_candidates([],[],2)
        self.assertEqual(selected,set());self.assertFalse(capped)

    def test_hit_mapping_resolves_only_unique_original_ids(self):
        with sqlite3.connect(self.db/'mapping'/(self.bucket+'.sqlite')) as con:
            self.assertEqual(ex_search.hit_source_keys(con,[self.nids[0],self.nids[2],self.nids[0]]),
                             {self.nids[0]:0,self.nids[2]:2})
            self.assertEqual(ex_search.hit_source_keys(con,[]),{})
            with self.assertRaises(ValueError):ex_search.hit_source_keys(con,['missing'])

    def test_candidate_view_keeps_noncontiguous_source_keys(self):
        target=self.root/'subset';calls=[]
        def run(cmd,stage):
            calls.append((cmd,stage))
            Path(str(target)+'.index').write_text('7\t0\t4\n91\t4\t4\n')
            Path(str(target)+'_h.index').touch()
        ex_search.candidate_view(run,'mmseqs','full',{7,91},target)
        self.assertEqual((self.root/'subset_keys.txt').read_text(),'7\n91\n')
        self.assertIn('--subdb-mode',calls[0][0]);self.assertEqual(len(calls),1)
        with self.assertRaises(ValueError):ex_search.candidate_view(run,'mmseqs','full',{7,92},target)

    def test_formal_mmseqs_subset_aligns_original_target_without_reindex(self):
        calls=[]
        ex_search.formal_mmseqs(lambda cmd,stage:calls.append(cmd),'mmseqs','query',
                               'subset','full','hits',self.root,4,50)
        self.assertEqual([cmd[1] for cmd in calls],['ungappedprefilter','align','convertalis'])
        self.assertEqual(calls[0][3],'subset');self.assertEqual(calls[1][3],'full')
        self.assertEqual(calls[1][4],self.root/'formal_pref')

    def test_missing_real_profiles_cannot_use_representative_search(self):
        (self.db/'ex_profile_manifest.json').unlink()
        with self.assertRaisesRegex(RuntimeError,'Real EX family profiles missing'):ex_search.load_manifest(self.db)

    def test_sequence_database_rejected_as_profile(self):
        (self.db/'profiles.dbtype').write_bytes(b'\x01\x00\x00\x00')
        with self.assertRaisesRegex(RuntimeError,'not a profile DB'):
            ex_search.gate(self.work/'filesdir/all.faa',self.db,self.root/'gate',1,lambda *args:None)


if __name__=='__main__':unittest.main()
