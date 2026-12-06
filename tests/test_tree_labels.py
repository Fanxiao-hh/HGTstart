import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
from tree_labels import render_unique
from member_artifacts import leaf_spans


class UniqueTips(unittest.TestCase):
    def test_query_reference_collision_retains_identity_and_tree(self):
        text = '(q:0.01,(ref:0.02,other:0.3)99:0.4)[comment];'
        names = dict(q='Fungi--species.XP_1.1@@2', ref='Fungi--species.XP_1.1@@2')
        result, proof = render_unique(text, names, 'q')
        self.assertEqual(result, '(Fungi--species.XP_1.1@@2:0.01,(Fungi--species.XP_1.1__ref_ref@@2:0.02,other:0.3)99:0.4)[comment];')
        self.assertEqual(proof['aliases'][0]['source_id'], 'ref')
        self.assertEqual(len(set(x[2] for x in leaf_spans(result))), 3)

    def test_reference_collisions_without_query_keep_both(self):
        result, proof = render_unique('(a:1,b:2,q:3);', {'a':'same@@7','b':'same@@7'}, 'q')
        self.assertEqual(len(proof['aliases']), 2)
        self.assertEqual(len(set(x[2] for x in leaf_spans(result))), 3)

    def test_preexisting_alias_cannot_create_collision(self):
        result, proof = render_unique('(q:1,r:2,x:3);', {'q':'s.g@@1','r':'s.g@@1','x':'s.g__ref_r@@1'}, 'q')
        self.assertEqual(len(set(x[2] for x in leaf_spans(result))), 3)

    def test_duplicate_raw_ids_still_fail(self):
        with self.assertRaises(ValueError): render_unique('(q:1,q:2);', {}, 'q')

    def test_missing_query_still_fails(self):
        with self.assertRaises(ValueError): render_unique('(a:1,b:2);', {}, 'q')

    def test_quoted_names_and_internal_labels_preserved(self):
        result, proof = render_unique("('q':1,r:2)q:3;", {'q':"s.O'Brien@@1",'r':"s.O'Brien@@1"}, 'q')
        self.assertTrue(result.endswith(')q:3;'))
        self.assertIn("'s.O''Brien@@1'", result)

    def test_no_collision_old_names_unchanged(self):
        result, proof = render_unique('(q:1,r:2);', {'q':'species.gene@@1'}, 'q')
        self.assertEqual(result, '(species.gene@@1:1,r:2);')
        self.assertEqual(proof['aliases'], [])

if __name__ == '__main__': unittest.main()
