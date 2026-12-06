"""Inclusive zero-active cutoffs, actual filter wiring, and reusable raw evidence."""
import contextlib,csv,importlib.machinery,importlib.util,io,json,sys,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock
ROOT=Path(__file__).resolve().parents[1];sys.path[:0]=[str(ROOT/'lib'),str(ROOT)]
from lib.thresholds import metric_thresholds,passes_metric_thresholds,nonnegative_threshold,percentage_threshold
import caller_steps as steps

def load(folder,name):
 l=importlib.machinery.SourceFileLoader('threshold_'+name,str(ROOT/folder/name));s=importlib.util.spec_from_loader(l.name,l);m=importlib.util.module_from_spec(s);l.exec_module(m);return m
INFER=load('blocks','inferHGT')

class MetricThresholdTests(unittest.TestCase):
 def test_zero_is_active_and_inclusive(self):
  self.assertTrue(passes_metric_thresholds(['0(0)']*3,metric_thresholds()))
  for i in range(2):
   a=['1(100)']*3;a[i]='-0.0001(100)';self.assertFalse(passes_metric_thresholds(a,metric_thresholds()))
  # Signed negative hBL is floored at 0.0 for -minHBL=0, while failing positive -minHBL.
  self.assertTrue(passes_metric_thresholds(['1(100)','1(100)','-0.0001(100)'],metric_thresholds()))
  self.assertFalse(passes_metric_thresholds(['1(100)','1(100)','-0.0001(100)'],metric_thresholds(minHBL=0.1)))
 def test_positive_cutoff_is_inclusive(self):
  self.assertTrue(passes_metric_thresholds(['5(90)','6(90)','7(90)'],metric_thresholds(5,6,7,90)))
  self.assertFalse(passes_metric_thresholds(['4.99(90)','6(90)','7(90)'],metric_thresholds(5,6,7,90)))
 def test_missing_nonfinite_and_malformed_never_pass_for_primary_or_confidence_pair(self):
  # Positions 0 and 1 (AI/hU and CHE/CHS) remain required and must be finite.
  for bad in ['NA(100)','nan(100)','inf(100)','1(NA)','1(nan)','1(inf)','1(-1)','1(101)','1','',None]:
   for i in (0,1):
    a=['1(100)']*3;a[i]=bad;self.assertFalse(passes_metric_thresholds(a,metric_thresholds()),(i,bad))
  self.assertFalse(passes_metric_thresholds([],metric_thresholds()))
 def test_chbl_is_diagnostic_only(self):
  # CHBL no longer vetoes sequence support; missing/nonfinite CHBL is tolerated.
  self.assertTrue(passes_metric_thresholds(['1(100)','1(100)','1(99.99)'],metric_thresholds(minCH=100)))
  self.assertTrue(passes_metric_thresholds(['1(100)','1(100)','1(NA)'],metric_thresholds(minCH=100)))
  self.assertTrue(passes_metric_thresholds(['1(100)','1(100)','1(nan)'],metric_thresholds(minCH=100)))
  # Malformed finite CHBL is still invalid evidence.
  self.assertFalse(passes_metric_thresholds(['1(100)','1(100)','1(101)'],metric_thresholds()))
  self.assertFalse(passes_metric_thresholds(['1(100)','1(100)','1(-1)'],metric_thresholds()))
 def test_ch_uses_min_of_che_and_chs(self):
  self.assertTrue(passes_metric_thresholds(['1(100)']*3,metric_thresholds(minCH=100)))
  for i in (0,1):
   a=['1(100)']*3;a[i]='1(99.99)';self.assertFalse(passes_metric_thresholds(a,metric_thresholds(minCH=100)))
  # CHBL alone below threshold does not reject.
  a=['1(100)','1(100)','1(99.99)'];self.assertTrue(passes_metric_thresholds(a,metric_thresholds(minCH=100)))
 def test_parser_range(self):
  for x in ['-1','nan','inf']:
   with self.assertRaises(Exception):nonnegative_threshold(x)
  with self.assertRaises(Exception):percentage_threshold('101')
 def test_all_caller_defaults_zero(self):
  for n in ['singleseq','multiseqs','singlegenome','multigenomes']:
   a=load('callers',n).parse_args(['-fl','x','-db','d','-id','1'])
   self.assertEqual([getattr(a,x) for x in ['minAI','minHU','minHBL','minCH']],[0]*4)
 def fixture(self,root,header=True):
  w=Path(root)/'sample_dir';w.mkdir();h='#GeneName\tRole\tDonor\tDN\tReceptor\tRN\tOut\tIn\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n'
  data=[]
  for name,ai in [('positive','5(100)'),('zero','0(100)'),('negative','-2(100)'),('missing','NA(100)')]:
   data.append('\t'.join([name,'asReceptor','d','NA','r','NA','out','in',ai,'3(100)','2(100)','1'])+'\n')
  raw=(h if header else '')+''.join(data);(w/'HGT_sample.info.txt').write_text(raw);(w/'HGT_sample.info.annotation.txt').write_text(raw);return w,raw
 def test_zero_default_filters_and_audits_without_reannotation(self):
  with tempfile.TemporaryDirectory() as td:
   w,raw=self.fixture(td)
   with mock.patch.object(INFER,'_add_annotations_swissprot',side_effect=AssertionError('no new search')),contextlib.redirect_stdout(io.StringIO()):INFER.run_add_annotation(str(w),'')
   result=(w/'HGT_sample.info.annotation.txt').read_text();self.assertIn('positive\t',result);self.assertIn('zero\t',result);self.assertNotIn('negative\t',result);self.assertNotIn('missing\t',result)
   self.assertEqual((w/'HGT_sample.info.annotation.unfiltered.txt').read_text(),raw)
   with (w/'HGT_metric_filter.tsv').open() as stream:audit=list(csv.DictReader(stream,delimiter='\t'))
   self.assertEqual([r['status'] for r in audit],['passed','passed','excluded','excluded'])
 def test_lowering_cutoff_reuses_cache_but_never_restores_negative(self):
  with tempfile.TemporaryDirectory() as td:
   w,raw=self.fixture(td)
   with mock.patch.object(INFER,'_add_annotations_swissprot',side_effect=AssertionError('no new search')),contextlib.redirect_stdout(io.StringIO()):
    INFER.run_add_annotation(str(w),'',minAI=5);self.assertNotIn('zero\t',(w/'HGT_sample.info.annotation.txt').read_text())
    INFER.run_add_annotation(str(w),'',minAI=0);text=(w/'HGT_sample.info.annotation.txt').read_text();self.assertIn('zero\t',text);self.assertNotIn('negative\t',text)
   self.assertEqual((w/'HGT_sample.info.annotation.unfiltered.txt').read_text(),raw)
 def test_empty_filtered_annotation_does_not_fall_back_to_raw(self):
  with tempfile.TemporaryDirectory() as td:
   w,raw=self.fixture(td,False)
   (w/'Query_sequences_id.txt').write_text('n__1@@100\tpositive\tpositive\tNA\tNA\tNA\tNA\tNA\n')
   with mock.patch.object(INFER,'_add_annotations_swissprot',side_effect=AssertionError('no new search')),mock.patch.object(INFER,'append_direction_columns'),contextlib.redirect_stdout(io.StringIO()):
    INFER.run_add_annotation(str(w),'',minAI=999)
    self.assertEqual((w/'HGT_sample.info.annotation.txt').read_text(),'')
    result=INFER.run_hgt_filter(str(w),str(w),nofilter=True,minAI=999)
   self.assertEqual(result['hgt_ids'],[])
 def test_nofilter_does_not_bypass_metrics_even_direct_api(self):
  import test_flank_filter as f
  kept,_,_,_=f.FlankFilterTests().run_filter(7,{3,4,5},nofilter=True,ai_values={3:-1,4:0,5:1})
  self.assertEqual(kept,{'p4','p5'})
 def test_global_merge_policy_marks_metric_semantics(self):
  a=SimpleNamespace(flank_n=3)
  self.assertEqual(steps._step3_filter_policy(a)['metric_cutoff_policy'],'finite-inclusive-zero-active-v1')
 def test_actual_zizipju_view_has_34_eligible_rows(self):
  import os
  raw_p=os.environ.get('HGTSTART_LOCAL_ZIZIPJU_TABLE','')
  p=Path(raw_p) if raw_p else Path()
  if not raw_p or not p.is_file():self.skipTest('Local external result package unavailable')
  with p.open() as stream:rows=list(csv.DictReader(stream,delimiter='\t'))
  eligible=[r for r in rows if passes_metric_thresholds([r[x] for x in ['AI(CHE)','hU(CHS)','hBL(CHBL)']],metric_thresholds())]
  self.assertEqual(len(eligible),34)

if __name__=='__main__':unittest.main(verbosity=2)
