import runpy
import tempfile
import unittest
from pathlib import Path


BUILD = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'blocks/buildtree'))


class NewickLabels(unittest.TestCase):
    def test_safe_label_stays_literal(self):
        self.assertEqual(BUILD['newick_leaf_label']('species.gene@@123'), 'species.gene@@123')

    def test_reserved_characters_and_quotes(self):
        label = "Fungi--species_(nom_inval).O'Brien:gene@@123"
        self.assertEqual(BUILD['newick_leaf_label'](label), "'Fungi--species_(nom_inval).O''Brien:gene@@123'")

    def test_single_pass_preserves_lengths_and_backslashes(self):
        with tempfile.TemporaryDirectory() as tmp:
            tree = Path(tmp) / 'tree'
            tree.write_text('(n__1@@2:0.125,n__10@@2:1.25)0.9:0.25;\n')
            BUILD['short_to_long'](tree, {'n__1@@2': r'species_(nom_inval).gene\1@@2',
                                          'n__10@@2': 'normal.gene@@2'})
            self.assertEqual(tree.read_text(), "('species_(nom_inval).gene\\1@@2':0.125,normal.gene@@2:1.25)0.9:0.25;\n")

    def test_unmapped_id_stays_unchanged(self):
        with tempfile.TemporaryDirectory() as tmp:
            tree = Path(tmp) / 'tree'
            text = '(n__1@@2:1,n__2@@2:2);\n'
            tree.write_text(text)
            BUILD['short_to_long'](tree, {'unused': 'taxon_(x)'})
            self.assertEqual(tree.read_text(), text)

    def test_query_must_survive_trimming(self):
        with tempfile.TemporaryDirectory() as tmp:
            phy = Path(tmp) / 'alignment.phy'
            phy.write_text('2 4\nn__10--2 AAAA\nn__2--2 AAAA\n')
            self.assertFalse(BUILD['phy_has_query'](phy, 'n__1@@2'))
            self.assertTrue(BUILD['phy_has_query'](phy, 'n__10@@2'))


if __name__ == '__main__':
    unittest.main()
