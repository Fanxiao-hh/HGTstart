from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
from flank_hits import best_hits, consensus_taxid


class BestHits(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.nid = 'n__1@@10'

    def write(self, suffix, rows):
        (self.root / (self.nid + suffix)).write_text(''.join(
            f'>ref_n__{idx}@@{tid}\n Score = {bits} bits, Expect = {evalue}\n'
            for idx, tid, bits, evalue in rows))

    def test_order_independent_across_files_and_within_buckets(self):
        rows = [(0, 10, 990, '0'), (1, 20, 60.8, '1e-99'), (2, 30, 867, '2e-80')]
        for suffix, other in [('_2refseq_ex', '_2refseq_hmm'), ('_2refseq_hmm', '_2refseq_ex')]:
            for hits in [rows, rows[::-1]]:
                self.write(suffix, hits)
                self.write(other, [(3, 40, 199, '1e-100')])
                self.assertEqual(best_hits(self.root, self.nid, 10), (False, 867, {'30':'ref_n__2@@30'}))

    def test_strict_round_two_and_authoritative_empty(self):
        self.write('_2refseq_ex', [(0, 30, 867, '0')])
        self.assertEqual(best_hits(self.root, self.nid, 10, merged_only=True), (False, 0, {}))
        self.write('_2refseq_merged', [])
        self.assertEqual(best_hits(self.root, self.nid, 10), (True, 0, {}))

    def test_tied_highest_hits_opposite_calls_and_later_hsp(self):
        self.write('_2refseq_merged', [(0,20,60,'1e-5'), (1,30,10,'1e-4')])
        with (self.root / (self.nid + '_2refseq_merged')).open('a') as out:
            out.write(' Score = 6e1 bits, Expect = 1e-99\n')
        combined, score, taxa = best_hits(self.root,self.nid,'10')
        self.assertEqual((combined,score,set(taxa)), (True,60,{'20','30'}))
        self.assertIsNone(consensus_taxid(taxa,'Fungi',{'20':'Fungi','30':'Other'}.get))
        self.assertEqual(consensus_taxid(taxa,'Fungi',lambda _: 'Fungi'), '20')
