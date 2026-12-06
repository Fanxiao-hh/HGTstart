import json,sys,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'lib'),str(ROOT)]
import caller_steps as cs
from genomic_context import read_gene_locations,coding_flank_proteins,FLANK_LOCUS_POLICY
from hgt_context_filter import candidate_context
import test_flank_filter as fixture

class CodingRule(unittest.TestCase):
 def fixture(self,folder):
  p=Path(folder)/'a.gff';a=[]
  for i in range(1,8):
   start=i*100
   for kind,att in [('gene',f'ID=g{i}'),('mRNA',f'ID=t{i};Parent=g{i}'),('CDS',f'Parent=t{i};protein_id=XP_{i}')]:
    a.append(f'c\t.\t{kind}\t{start}\t{start+50}\t.\t+\t.\t{att}')
   a.extend([f'c\t.\tgene\t{start+60}\t{start+80}\t.\t+\t.\tID=r{i}',f'c\t.\tlnc_RNA\t{start+60}\t{start+80}\t.\t+\t.\tID=XR_{i};Parent=r{i}'])
  a.extend(['c\t.\tmRNA\t300\t350\t.\t+\t.\tID=t3b;Parent=g3','c\t.\tCDS\t300\t350\t.\t+\t.\tParent=t3b;protein_id=NP_3b'])
  p.write_text('\n'.join(reversed(a))+'\n');return p
 def test_actual_step0_selector_counts_loci_not_rna_or_isoforms(self):
  with tempfile.TemporaryDirectory() as td:
   g=self.fixture(td);a=SimpleNamespace(flank_n=3,gff=str(g),gff3=None,gtf=None)
   self.assertEqual(set(cs.collect_flanking_gene_ids(a,['XP_4'])),{'XP_1','XP_2','XP_3','NP_3b','XP_5','XP_6','XP_7'})
   d=read_gene_locations(g);ctx=candidate_context(d,['XP_4'],3)['XP_4']
   self.assertEqual(ctx['up_positions'],[3,2,1]);self.assertEqual(ctx['down_positions'],[5,6,7]);self.assertEqual(ctx['total_genes'],7)
 def test_target_isoform_locus_not_counted_as_flank(self):
  with tempfile.TemporaryDirectory() as td:
   d=read_gene_locations(self.fixture(td))
   self.assertEqual(set(coding_flank_proteins(d,['NP_3b'],1)),{'XP_2','XP_4'})
   self.assertEqual(coding_flank_proteins(d,['XP_'],1),[])
 def test_real_filter_rna_cannot_satisfy_flank_n(self):
  f=fixture.FlankFilterTests();kept,_,_,audit=f.run_filter(5,{3},3,rna_positions=[150,250,350,450])
  self.assertEqual(kept,set());self.assertIn('insufficient_upstream_genes',audit[0]['reasons']);self.assertEqual(audit[0]['total_genes'],'5');self.assertEqual(audit[0]['flank_locus_policy'],FLANK_LOCUS_POLICY)
 def test_real_filter_contiguous_candidates_ignore_intervening_rna(self):
  f=fixture.FlankFilterTests();kept,_,flanks,audit=f.run_filter(8,{4,5},3,rna_positions=[450])
  self.assertEqual(kept,{'p4','p5'});self.assertEqual({r['block_genes'] for r in audit},{'2'});self.assertTrue(flanks['p4']['DOWN1'].endswith('(p6)'))
 def test_old_merge_marker_does_not_skip_new_filter(self):
  with tempfile.TemporaryDirectory() as td:
   a=SimpleNamespace(workdir=td,case=1,flank_n=3);p=Path(td)/'.merged.step3';p.touch()
   with mock.patch.object(cs,'step4_annotate') as run:
    with self.assertRaisesRegex(RuntimeError,'older or different'):cs.merge_step3(a)
    run.assert_not_called()
   Path(str(p)+'.policy.json').write_text(json.dumps(cs._step3_filter_policy(a)))
   self.assertTrue(cs._completed_step3_filter(a,str(p)))
   a.flank_n=4
   with self.assertRaises(RuntimeError):cs._completed_step3_filter(a,str(p))
 def test_step0_metadata_and_resume_guard(self):
  with tempfile.TemporaryDirectory() as td:
   a=SimpleNamespace(workdir=td,flank_n=3,th=4,pj=2,resume=True,target='XP_4',qid_file=str(Path(td)/'Query_sequences_id.txt'))
   Path(a.qid_file).write_text('n__1@@1\td\tXP_4\tinput.faa\tXP_4\tMULTISEQS\tNA\tNA\tNA\tTARGET\n')
   with self.assertRaisesRegex(RuntimeError,'unverified flank-locus'):cs.step0_split_multi(a)
   cs.record_step0_flank_n(a,True);m=json.loads((Path(td)/'.hgtstart_step0.json').read_text());self.assertEqual(m['flank_locus_policy'],FLANK_LOCUS_POLICY)
   cs.step0_split_multi(a);self.assertEqual(a.target_resolved,'n__1@@1')
 def test_global_filter_forwards_threads_engine_and_n(self):
  a=SimpleNamespace(case=494,workdir='w',db='d',gnm='g',fl='f',target_resolved='q',singleseq_mode=False,gff3='a.gff',gtf=None,gff=None,nofilter=False,taxonresolution=3,flank_n=3,th=4,pj=2,sst='diamond')
  with mock.patch.object(cs,'run') as run:cs.step4_annotate(a)
  cmd=run.call_args.args[0]
  for k,v in [('-fn','3'),('-thd','8'),('-sst','diamond')]:self.assertEqual(cmd[cmd.index(k)+1],v)

if __name__=='__main__':unittest.main(verbosity=2)
