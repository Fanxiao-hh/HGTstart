"""Real local processes and fake scientific tools; no biological validation."""
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
import case_pipeline as cp
import flanking_cases as fc
from flanking_cache import partition_completed

HOG = '''import sys
from pathlib import Path
a=sys.argv
p=Path(a[a.index('-o')+1]);p.mkdir(exist_ok=True)
(p/'search_db.faa').write_text('>ref\\nMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAA\\n')
'''
TREE = '''import json,sys,time
from pathlib import Path
a=sys.argv;q=Path(a[a.index('-q')+1]);nid=q.name
assert '-round2-faa' in a and '--search-only' in a
db=Path(a[a.index('-round2-db')+1]).parent
with (db/'events').open('a') as f:f.write(json.dumps(['start',nid,time.time(),a[a.index('-th')+1]])+'\\n')
time.sleep(.4 if nid.startswith('n__1@') else .1)
if (db/'fail').exists() and nid.startswith('n__2@'):sys.exit(7)
p=Path(a[a.index('-o')+1]);p.mkdir()
if not (db/'missing').exists():
 (p/(nid+'_2refseq_merged')).write_text('' if nid.startswith('n__2@') else q.read_text())
with (db/'events').open('a') as f:f.write(json.dumps(['end',nid,time.time()])+'\\n')
'''


class CasesTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='hgt flank $ ')
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.root = self.base / 'code'
        for name in ['lib', 'blocks']:
            (self.root / name).mkdir(parents=True)
        for name in ['flanking_cases.py', 'case_pipeline.py']:
            shutil.copy2(ROOT / 'lib' / name, self.root / 'lib' / name)
        for name in ['round1_pool.py', 'protein_quality.py', 'ex_step2.py', 'caller_steps.py']:
            shutil.copy2(ROOT / 'lib' / name, self.root / 'lib' / name)
        (self.root / 'lib/flank_pool.py').write_text(
            "def prepare(attempt, nid, db, threads, searchtool, sampling):\n"
            "    return {'mode':'database','database':db+'/round2.faa.dmnd'}\n")
        (self.root / 'lib/ex_families.py').write_text('def search_dir(db): return db+"/exclude"\n')
        (self.root / 'blocks/buildhog').write_text(HOG)
        (self.root / 'blocks/buildtree').write_text(TREE)
        self.work = self.base / 'work'
        (self.work / 'filesdir').mkdir(parents=True)
        self.db = self.base / 'database'
        (self.db / 'subdb').mkdir(parents=True)
        (self.db / 'READY').write_text('verified\n')
        self.fasta = self.base / 'species.faa'
        self.fasta.write_text('>p1\nMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAA\n>p2\nMCCCMCCCMCCCMCCCMCCCMCCCMCCCMCCCMCCCMCCC\n')
        self.args = SimpleNamespace(workdir=str(self.work), database=str(self.db),
                                    file=str(self.fasta), taxid=100, searchtool='diamond')
        self.flanks = [('p1', 'n__1@@100', 'ONDEMAND'), ('p2', 'n__2@@100', 'ONDEMAND')]
        self.seqs = {'n__1@@100': 'MAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAA', 'n__2@@100': 'MCCCMCCCMCCCMCCCMCCCMCCCMCCCMCCCMCCCMCCC'}
        self.config = dict(executor='local', jobs=2, threads=1, max_slots=2,
                           allocated_slots=3, poll_seconds=.02)
        self.root_patch = patch.object(fc, 'ROOT', self.root)
        self.root_patch.start(); self.addCleanup(self.root_patch.stop)
        self.env_patch = patch.dict(os.environ, {}, clear=False)
        self.env_patch.start(); self.addCleanup(self.env_patch.stop)
        for key in ['SLURM_CPUS_PER_TASK', 'LSB_DJOB_NUMPROC']:
            os.environ.pop(key, None)

    def run_cases(self, **config):
        return fc.run_search_cases(self.args, self.flanks, self.seqs, dict(self.config, **config))

    def test_concurrent_cases_single_publish_zero_hit_reused(self):
        result = self.run_cases()
        events = [json.loads(x) for x in (self.db / 'events').read_text().splitlines()]
        starts = [x for x in events if x[0] == 'start']
        ends = [x for x in events if x[0] == 'end']
        self.assertLess(max(x[2] for x in starts), min(x[2] for x in ends))
        self.assertEqual(result['cases'], 2)
        self.assertEqual((self.work/'filesdir/n__2@@100_2refseq_merged').stat().st_size, 0)
        before = (self.db/'events').read_bytes()
        self.run_cases()
        self.assertEqual(before, (self.db/'events').read_bytes())

    def test_subset_reuses_completed_zero_hit_without_new_batch(self):
        self.run_cases()
        before = (self.db / 'events').read_bytes()
        remaining = partition_completed(self.args, self.flanks[1:], self.seqs, self.config)
        self.assertEqual(remaining, [])
        self.assertEqual(before, (self.db / 'events').read_bytes())

    def test_completion_reuse_requires_sequence_database_tool_and_identity(self):
        self.run_cases()
        changed = dict(self.seqs, **{'n__2@@100': 'MDDDMDDDMDDDMDDDMDDDMDDDMDDDMDDDMDDDMDDD'})
        self.assertEqual(partition_completed(self.args, self.flanks, changed, self.config), self.flanks[1:])
        other = [('other_species_p1', 'n__1@@100', 'ONDEMAND')]
        self.assertEqual(partition_completed(self.args, other, self.seqs, self.config), other)
        self.assertEqual(partition_completed(self.args, self.flanks, self.seqs, dict(self.config, threads=2)), self.flanks)
        (self.db / 'READY').write_text('new database revision\n')
        self.assertEqual(partition_completed(self.args, self.flanks, self.seqs, self.config), self.flanks)

    def test_changed_published_file_blocks_completion_reuse(self):
        self.run_cases()
        (self.work / 'filesdir/n__2@@100_2refseq_merged').write_text('changed')
        with self.assertRaisesRegex(ValueError, 'Published flank output changed'):
            partition_completed(self.args, self.flanks, self.seqs, self.config)

    def test_failure_blocks_publication_retry_only_failed_case(self):
        (self.db/'fail').touch()
        with self.assertRaises(cp.PipelineError): self.run_cases()
        self.assertFalse(list((self.work/'filesdir').glob('*_2refseq*')))
        (self.db/'fail').unlink()
        result = self.run_cases(retry_failed=True)
        events = [json.loads(x) for x in (self.db/'events').read_text().splitlines()]
        self.assertEqual(sum(x[:2] == ['start','n__1@@100'] for x in events), 1)
        self.assertEqual(sum(x[:2] == ['start','n__2@@100'] for x in events), 2)
        self.assertEqual(result['status'], 'DONE')

    def test_success_exit_without_output_is_failure(self):
        (self.db/'missing').touch()
        with self.assertRaises(cp.PipelineError): self.run_cases()
        self.assertFalse((self.work/'filesdir/flanking_cases_latest.json').exists())

    def test_existing_output_preserved_before_replacement(self):
        old = self.work/'filesdir/n__1@@100_2refseq_merged';old.write_text('old no useful hits\n')
        old_ex = self.work/'filesdir/n__1@@100_2refseq_ex';old_ex.write_text('superseded\n')
        r = self.run_cases();batch = Path(r['manifest']).parent
        self.assertEqual((batch/'pre_publish_backup'/old.name).read_text(), 'old no useful hits\n')
        self.assertEqual(old_ex.read_text(), 'superseded\n')
        self.run_cases()  # publication remains idempotent

    def test_changed_completed_output_blocks_reuse(self):
        r = self.run_cases()
        Path(r['results'][0]['outputs']['_2refseq_merged']['path']).write_text('corrupt')
        with self.assertRaisesRegex(ValueError, 'Changed flank output'):self.run_cases()

    def test_homopolymer_query_is_published_as_unassessed(self):
        self.seqs['n__2@@100']='T'*233
        self.run_cases()
        quality=json.loads((self.work/'filesdir/n__2@@100_2refseq_quality.json').read_text())
        self.assertEqual(quality['status'],'unassessed')
        self.assertEqual(quality['excluded'][0]['reason'],'homopolymer_uninformative')
        events=[json.loads(line) for line in (self.db/'events').read_text().splitlines()]
        self.assertFalse(any(event[1]=='n__2@@100' for event in events))

    def test_budget_and_local_allocation_checks(self):
        with self.assertRaisesRegex(ValueError, 'allocation'): self.run_cases(allocated_slots=2)
        with self.assertRaisesRegex(ValueError, 'worker exceeds'): self.run_cases(threads=3)
        with self.assertRaisesRegex(ValueError, 'internal'):
            fc.validate_config(dict(executor='lsf',queue='sr650',threads=8,jobs=48,max_slots=384,account_max_slots=801))
        with self.assertRaisesRegex(ValueError, 'internal'):
            fc.validate_config(dict(executor='lsf',queue='other',threads=1,jobs=1,max_slots=1))

    def test_single_core_default_without_scheduler_or_configuration(self):
        with patch.dict(os.environ, {}, clear=True):
            config=fc.local_config(1)
            result=fc.run_search_cases(self.args,self.flanks,self.seqs,config)
        self.assertEqual(result['cases'],2)
        self.assertEqual(result['config']['jobs'],1)

    def test_real_flanking_cli_uses_prepared_cases_and_mapping(self):
        import importlib.machinery
        loader = importlib.machinery.SourceFileLoader('parallel_cli_fixture', str(ROOT/'lib/flanking_blast'))
        spec = importlib.util.spec_from_loader(loader.name,loader)
        module = importlib.util.module_from_spec(spec);loader.exec_module(module)
        with patch.dict(os.environ, {'HGTSTART_FLANK_CASES':json.dumps(self.config)}):
            rc = module.main(['--protein-ids','p1,p2','-fl',str(self.fasta),
                              '-db',str(self.db),'-w',str(self.work),'-id','100','-quiet','-th','1'])
        self.assertEqual(rc,0)
        self.assertEqual(cp.load(self.work/'filesdir/flanking_cases_latest.json')['cases'],2)
        self.assertTrue((self.work/'flanking_gene_map.tsv').is_file())
        self.assertFalse((self.work/'Query_sequences_id.txt').exists())

    def test_global_stage_alone_receives_parallel_configuration(self):
        args = SimpleNamespace(fl='sample.faa', workdir=str(self.work), th=1, pj=1, case=4, step='12345')
        plan = cp.make_plan(args, 'multiseqs', ['-case','4','-step','12345'])
        plan['flanking_cases'] = dict(self.config)
        sup = cp.Supervisor(plan, executor='local', retry_failed=True)
        sup.folder.mkdir(parents=True)
        for phase in plan['phases']:
            task = sup.prepare(phase,1)
            env = task['job'].get('environment', {})
            self.assertEqual(bool(env), phase['step']=='4')
            if env:
                self.assertTrue(json.loads(env['HGTSTART_FLANK_CASES'])['retry_failed'])







if __name__ == '__main__':unittest.main()
