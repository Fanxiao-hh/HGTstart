import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from lib.evidence_flanks import select_flanks
from lib.hgt_context_filter import candidate_context
class EvidenceFlanks(unittest.TestCase):
 def fixture(self,count=15,candidates=(8,)):
  names={i:'p'+str(i) for i in range(1,count+1)}
  d={'genechrom':{n:'c' for n in names.values()},'genelocation':{'c':names},'genelocationt':{'c':{n:i for i,n in names.items()}}}
  return d,candidate_context(d,['p'+str(i) for i in candidates],3)
 def test_skips_nohit_and_unclassifiable_both_sides(self):
  d,c=self.fixture();bad={7:'no_hit',6:'unclassifiable_hit',9:'no_hit',11:'no_hit'}
  select_flanks(d,c,3,lambda ch,p:bad.get(p,'hit'),lambda f:self.fail('unneeded search'))
  self.assertEqual(c['p8']['up_positions'],[5,4,3]);self.assertEqual(c['p8']['down_positions'],[10,12,13])
  self.assertEqual(c['p8']['total_genes'],15)
 def test_unknown_must_resolve_and_is_batched(self):
  d,c=self.fixture();done=set();batches=[]
  def resolve(f):batches.append(f);done.update(f)
  select_flanks(d,c,3,lambda ch,p:'hit' if (ch,p) in done else 'unknown',resolve)
  self.assertEqual([len(x) for x in batches],[2,2,2]);self.assertEqual(c['p8']['up_positions'],[7,6,5])
 def test_unfinished_search_blocks(self):
  d,c=self.fixture()
  with self.assertRaisesRegex(RuntimeError,'complete evidence'):select_flanks(d,c,3,lambda *a:'unknown',lambda f:None)
 def test_failed_search_never_silent_skip(self):
  d,c=self.fixture()
  def fail(f):raise RuntimeError('search failed')
  with self.assertRaisesRegex(RuntimeError,'search failed'):select_flanks(d,c,3,lambda *a:'unknown',fail)
 def test_boundary_and_all_zero_terminate(self):
  d,c=self.fixture()
  select_flanks(d,c,3,lambda *a:'no_hit',lambda f:None)
  self.assertEqual(c['p8']['up_positions'],[]);self.assertEqual(len(c['p8']['up_skipped']),7)
  self.assertIn('insufficient_upstream_hit_genes',c['p8']['reasons'])
 def test_contiguous_block_same_frontiers(self):
  d,c=self.fixture(candidates=(7,8))
  select_flanks(d,c,3,lambda *a:'hit',lambda f:None)
  self.assertEqual(c['p7']['up_positions'],[6,5,4]);self.assertEqual(c['p8']['down_positions'],[9,10,11])
 def test_other_candidates_require_hit_too(self):
  d,c=self.fixture(candidates=(6,8))
  select_flanks(d,c,3,lambda ch,p:'no_hit' if p==6 else 'hit',lambda f:None)
  self.assertEqual(c['p8']['up_positions'],[7,5,4])
if __name__=='__main__':unittest.main()
