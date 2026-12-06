import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
import ex_search as ex


class NativeProfileGateTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)
        self.source=self.root/'profiles';self.query=self.root/'queries.faa'
        for suffix in ('','.index','_h','_h.index','.lookup','.source'):
            Path(str(self.source)+suffix).write_bytes(b'test\n')
        for suffix,kind in [('.dbtype',2),('_h.dbtype',12),('.idx.dbtype',9)]:
            Path(str(self.source)+suffix).write_bytes(struct.pack('<I',kind))
        for suffix in ('.idx','.idx.index','_unrelated','_msa'):
            Path(str(self.source)+suffix).write_bytes(b'not native profile data')
        self.manifest=dict(route_id='route',profile_route_id='profile',profiles=dict(mmseqs_profile_db='profiles'))
        self.commands=[];self.inputs={}

    def tearDown(self):self.tmp.cleanup()

    def runner(self,cmd,stage):
        cmd=list(map(str,cmd));self.commands.append((cmd,stage))
        if cmd[1]=='createdb':self.inputs[cmd[3]]=list(ex.fasta_records(Path(cmd[2])))
        elif cmd[1]=='convertalis':
            Path(cmd[5]).write_text(''.join(h.decode().split()[0]+'\tEXF000000123\t1e-12\t100\n' for h,s in self.inputs[cmd[2]]))

    def gate(self,count):
        self.query.write_bytes(b''.join(('>q%d description\nMALW\n'%i).encode() for i in range(count)))
        with patch.object(ex,'load_manifest',return_value=self.manifest),patch.object(ex,'find_tool',return_value='mmseqs'):
            return ex.gate(self.query,self.root,self.root/'gate',4,self.runner)

    def test_native_view_excludes_index_and_unrelated_files(self):
        target,files=ex.native_profile_view(self.source,self.root/'view')
        self.assertEqual(struct.unpack('<I',Path(str(target)+'.dbtype').read_bytes())[0],2)
        self.assertFalse(Path(str(target)+'.idx').exists())
        self.assertTrue(all((target.parent/f['name']).is_symlink() for f in files))
        self.assertFalse(any('.idx' in f['name'] or 'unrelated' in f['name'] or '_msa' in f['name'] for f in files))

    def test_split_records_and_headers_are_kept(self):
        for suffix in ('','_h'):
            path=Path(str(self.source)+suffix);path.rename(Path(str(path)+'.0'))
        target,files=ex.native_profile_view(self.source,self.root/'view')
        self.assertTrue(Path(str(target)+'.0').exists())
        self.assertTrue(Path(str(target)+'_h.0').exists())

    def test_wrong_type_rejected_before_any_search(self):
        Path(str(self.source)+'.dbtype').write_bytes(struct.pack('<I',1))
        with self.assertRaisesRegex(RuntimeError,'not a profile DB'):self.gate(1)
        self.assertEqual(self.commands,[])

    def test_missing_header_rejected(self):
        Path(str(self.source)+'_h.index').unlink()
        with self.assertRaisesRegex(RuntimeError,'Missing native profile component'):self.gate(1)

    def test_no_stale_view_reuse(self):
        (self.root/'view').mkdir()
        with self.assertRaises(FileExistsError):ex.native_profile_view(self.source,self.root/'view')

    def test_batches_exhaustive_flags_and_output_cover_every_query(self):
        result=self.gate(501)
        self.assertEqual([b['query_count'] for b in result['batches']],[250,250,1])
        self.assertEqual(set(result['queries']),{'q%d'%i for i in range(501)})
        self.assertTrue(all(v['families']==[123] for v in result['queries'].values()))
        searches=[cmd for cmd,stage in self.commands if cmd[1]=='search']
        self.assertEqual(len(searches),3)
        for cmd in searches:
            self.assertEqual(cmd[cmd.index('--exhaustive-search')+1],'1')
            self.assertEqual(cmd[cmd.index('-e')+1],'100')
            self.assertEqual(cmd[cmd.index('-s')+1],'6')
            self.assertFalse(Path(cmd[3]+'.idx').exists())
        self.assertEqual(result['profile_copy_bytes'],0)
        self.assertEqual(result['parameters']['version'],7)

    def test_final_reported_evalue_is_filtered_explicitly(self):
        original=self.runner
        def over(cmd,stage):
            original(cmd,stage)
            if cmd[1]=='convertalis':Path(cmd[5]).write_text('q0\tEXF000000123\t100\t50\nq0\tEXF000000456\t101\t50\n')
        self.runner=over;result=self.gate(1)
        self.assertEqual(result['queries']['q0']['families'],[123])
        self.assertEqual(result['queries']['q0']['family'],'NA')
        self.assertEqual(result['hits_above_candidate_threshold'],1)

    def test_weak_candidate_does_not_assign_paralog_family(self):
        original=self.runner
        def weak(cmd,stage):
            original(cmd,stage)
            if cmd[1]=='convertalis':Path(cmd[5]).write_text('q0\tEXF000000123\t1\t100\n')
        self.runner=weak;result=self.gate(1)['queries']['q0']
        self.assertEqual(result['families'],[123])
        self.assertEqual(result['family'],'NA')
        self.assertEqual(result['classification_families'],[])
        self.assertEqual(result['tied_best_families'],[])

    def test_assignment_threshold_is_separate_from_candidate_score(self):
        original=self.runner
        def mixed(cmd,stage):
            original(cmd,stage)
            if cmd[1]=='convertalis':Path(cmd[5]).write_text('q0\tEXF000000123\t1e-12\t50\nq0\tEXF000000456\t1\t500\n')
        self.runner=mixed;result=self.gate(1)['queries']['q0']
        self.assertEqual(result['families'],[123,456])
        self.assertEqual(result['family'],'EXF000000123')
        self.assertEqual(result['classification_families'],[123])

    def test_candidate_cap_counts_weak_hits_too(self):
        original=self.runner
        def weak(cmd,stage):
            original(cmd,stage)
            if cmd[1]=='convertalis':Path(cmd[5]).write_text('q0\tEXF000000123\t1\t100\n')
        self.runner=weak
        with patch.dict(ex.PARAMETERS,recovered_max_seqs=1):
            with self.assertRaisesRegex(RuntimeError,'candidate cap'):self.gate(1)

    def test_empty_batch_publishes_empty_gate_without_tool_execution(self):
        result=self.gate(0)
        self.assertEqual(result['queries'],{})
        self.assertEqual(self.commands,[])

    def test_duplicate_query_ids_rejected(self):
        self.query.write_text('>same\nMALW\n>same\nMALF\n')
        with patch.object(ex,'load_manifest',return_value=self.manifest),patch.object(ex,'find_tool',return_value='mmseqs'):
            with self.assertRaisesRegex(ValueError,'must be unique'):
                ex.gate(self.query,self.root,self.root/'gate',4,self.runner)
        self.assertEqual(self.commands,[])

    def test_unknown_batch_query_rejected(self):
        original=self.runner
        def bad(cmd,stage):
            original(cmd,stage)
            if cmd[1]=='convertalis':Path(cmd[5]).write_text('foreign\tEXF000000123\t1e-12\t100\n')
        self.runner=bad
        with self.assertRaisesRegex(ValueError,'outside query batch'):self.gate(1)
        self.assertFalse((self.root/'gate/gate_families.json').exists())


if __name__=='__main__':unittest.main()
