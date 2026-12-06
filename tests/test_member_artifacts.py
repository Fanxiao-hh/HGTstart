import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import member_artifacts as ma
import caller_steps as cs


class QueryProjection(unittest.TestCase):
    def test_exact_tip_preserves_internal_support_lengths_and_comments(self):
        source = '(rep:1.25,rep_extra:2[rep],(third:3,fourth:4)rep:5)0.9;\n'
        self.assertEqual(ma.tree(source, 'rep', 'member'),
                         '(member:1.25,rep_extra:2[rep],(third:3,fourth:4)rep:5)0.9;\n')

    def test_quoted_tip_apostrophes_and_reserved_member(self):
        self.assertEqual(ma.tree("('O''Brien':0.2,other:1);", "O'Brien", 'member:(1)'),
                         "('member:(1)':0.2,other:1);")

    def test_member_already_present_is_not_duplicated(self):
        text = '(rep:1,member:2,other:3);'
        self.assertEqual(ma.tree(text, 'rep', 'member'), text)

    def test_missing_or_duplicate_query_fails(self):
        for text, rep, member in [('(other:1);', 'rep', 'member'),
                                  ('(rep:1,rep:2);', 'rep', 'member'),
                                  ('(member:1,member:2);', 'rep', 'member')]:
            with self.assertRaises(ValueError):
                ma.tree(text, rep, member)

    def test_phylip_changes_only_query_identifier(self):
        src = '2 4\nn__1--2  MA-A\nn__10--2 ACTG\n'
        self.assertEqual(ma.alignment(src, 'n__1@@2', 'n__3@@2'),
                         '2 4\nn__3--2  MA-A\nn__10--2 ACTG\n')
        with self.assertRaises(ValueError):
            ma.alignment(src, 'n__99@@2', 'n__3@@2')

    def test_blast_inherits_evidence_without_renaming_subjects(self):
        text = 'Query= rep\n\n>rep subject\n Score = 75, Expect = 1e-7\nQuery  1  MAA 3\n'
        self.assertEqual(ma.blast(text, 'rep', 'member'), text.replace('Query= rep', 'Query= member'))

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        for name in ['filesdir', 'treedir', 'bt_0']:
            (self.root / name).mkdir()
        self.args = SimpleNamespace(workdir=str(self.root))
        self.rep, self.member = 'n__1@@2', 'n__3@@2'
        self.names = {self.rep: 'rep.gene@@2', self.member: 'member.gene@@2'}
        self.out = self.root / 'bt_0'
        (self.out / (self.rep + '.treefile')).write_text('(rep.gene@@2:1,other:2);\n')
        (self.out / (self.rep + '.phy.txt')).write_text('2 4\nn__1--2 AAAA\nother ACTG\n')
        (self.out / 'short2long.tsv').write_text('n_other\tother\n')
        for suffix in ['_2refseq_ex', '_2refseq_hmm']:
            (self.out / (self.rep + suffix)).write_text('Query= ' + self.rep + '\n Score = 75\n')

    def tearDown(self):
        self.tmp.cleanup()

    def collect(self, flank=False):
        cs._collect_subgroup_artifacts(self.args, 0, self.rep, [self.rep, self.member],
                                      flank, str(self.out), self.names)

    def test_long_valid_output_name_has_short_atomic_temporary(self):
        destination = self.root / ('a' * 240 + '.treefile')
        ma.publish(destination, '(query:1,other:2);\n')
        self.assertEqual(destination.read_text(), '(query:1,other:2);\n')
        self.assertFalse(list(self.root.glob('.member-output-*')))

    def test_real_collection_and_cleanup_proof(self):
        self.collect()
        tree = self.root / 'treedir/member.gene@@2.treefile'
        self.assertIn('member.gene@@2', [v[2] for v in ma.leaf_spans(tree.read_text())])
        for suffix in ['_2refseq_ex', '_2refseq_hmm']:
            self.assertIn('Query= ' + self.member, (self.root / 'filesdir' / (self.member + suffix)).read_text())
        proof = cs._step2_cleanup_entry(self.args, 0, self.rep, [self.rep, self.member],
                                       False, defn_map=self.names)
        self.assertIsNotNone(proof)
        record = json.loads((self.root / 'filesdir/member_projections/g0.json').read_text())
        self.assertIn('not independent', record['evidence'])
        tree.write_text('(corrupt:1);')
        self.assertIsNone(cs._step2_cleanup_entry(self.args, 0, self.rep, [self.rep, self.member],
                                                False, defn_map=self.names))

    def test_flanking_members_get_search_evidence_only(self):
        self.collect(flank=True)
        self.assertFalse(list((self.root / 'treedir').iterdir()))
        self.assertTrue((self.root / 'filesdir' / (self.member + '_2refseq_ex')).exists())
        self.assertIsNotNone(cs._step2_cleanup_entry(self.args, 0, self.rep, [self.rep, self.member],
                                                   True, defn_map=self.names))

    def test_failed_projection_never_publishes_completion_record(self):
        (self.out / (self.rep + '.treefile')).write_text('(other:2);')
        with self.assertRaises(ValueError):
            self.collect()
        self.assertFalse((self.out / 'member_projection.json').exists())


if __name__ == '__main__':
    unittest.main()
