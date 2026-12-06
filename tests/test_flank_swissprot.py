"""Swiss prescreen and final thin vote use the same five ranked subjects."""
import tempfile
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from lib.flank_swissprot import classify
from lib.flank_votes import merged_vote, vote

class SwissClassificationTests(unittest.TestCase):
    rank = staticmethod({'10':'host','11':'host','21':'other1','22':'other2'}.get)
    def hits(self, taxids):
        return [('id%d'%i,t,100-i) for i,t in enumerate(taxids)]
    def test_first_foreign_is_outvoted(self):
        for ids in [('21','11','11','11','11'),('21','22','11','11','11')]:
            lines = ['q\t%d\t%s OX=%s\n'%(score,s,t) for s,t,score in self.hits(ids)]
            self.assertEqual(classify(reversed(lines),{'q':'10'},self.rank)['q']['reason'],'same')
    def test_swiss_minority_and_fewer_hits_need_thin(self):
        for ids in [('11','11','21','22','21'),('11','21','22','21','22'),('11','11','21')]:
            self.assertNotEqual(vote(self.hits(ids),'10',self.rank)['reason'],'same')
    def test_thin_uses_actual_votes(self):
        for ids, expected in [(('11','21','11'),'same'),(('11','21','22'),'foreign'),
                              (('11','21'),'not_passed'),((),'not_passed'),(('11','99'),'same')]:
            self.assertEqual(vote(self.hits(ids),'10',self.rank,final=True)['reason'],expected)
    def test_duplicate_subject_and_self_do_not_vote(self):
        hits=self.hits(('10','11','21'))+[('id1','11',91)]
        v=vote(hits,'10',self.rank,final=True)
        self.assertEqual((v['same_votes'],v['other_votes'],v['reason']),(1,1,'not_passed'))
    def test_round2_file_is_sorted_globally(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'q_2refseq_merged'
            ids=('21','21','11','11','11','22')
            path.write_text(''.join('>n__%d@@%s\n Score = %d bits\n'%(i,ids[i],100-i) for i in reversed(range(6))))
            self.assertEqual(merged_vote(tmp,'q','10',self.rank)['reason'],'same')
