import importlib.machinery
import importlib.util
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'lib'))

import caller_steps as cs
import member_artifacts
import tree_labels


def _load_buildtree():
    loader = importlib.machinery.SourceFileLoader('buildtree_mod', str(ROOT / 'blocks' / 'buildtree'))
    spec = importlib.util.spec_from_loader('buildtree_mod', loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


class GlaucophytaTipSyncDev19112Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bt = _load_buildtree()
        # Synthetic taxdump covering Glaucophyta (2762 -> 38254 -> 2759),
        # Viridiplantae (3702 -> 35493 -> 33090 -> 2759),
        # Rhodophyta (2806 -> 2763 -> 2759),
        # Amoebozoa (44689 -> 2605435 Evosea -> 554915 -> 2759),
        # Excavata (5691 -> 33682 Euglenozoa -> 2611352 Discoba -> 2759),
        # Stramenopiles (2850 -> 2836 -> 33634 -> 2759),
        # Archaea classic & 2025 ICNP (2190 -> 28890 Euryarchaeota -> 3384107 Methanobacteriati -> 2157 Archaea)
        cls.parent = {
            '2762': '2761', '2761': '38254', '38254': '2759',
            '3702': '3701', '3701': '35493', '35493': '33090', '33090': '2759',
            '2806': '2805', '2805': '2763', '2763': '2759',
            '44689': '44688', '44688': '2605435', '2605435': '554915', '554915': '2759',
            '5691': '5690', '5690': '33682', '33682': '2611352', '2611352': '2759',
            '2850': '2849', '2849': '2836', '2836': '33634', '33634': '2759',
            '2190': '2189', '2189': '28890', '28890': '3384107', '3384107': '2157',
            '562': '561', '561': '1224', '1224': '3379134', '3379134': '2',
        }
        cls.rank = {
            '2759': 'domain', '2157': 'domain', '2': 'domain',
            '2762': 'species', '2761': 'genus', '38254': 'class',
            '3702': 'species', '3701': 'genus', '35493': 'phylum', '33090': 'kingdom',
            '2806': 'species', '2805': 'genus', '2763': 'phylum',
            '44689': 'species', '44688': 'genus', '2605435': 'phylum', '554915': 'clade',
            '5691': 'species', '5690': 'genus', '33682': 'phylum', '2611352': 'clade',
            '2850': 'species', '2849': 'genus', '2836': 'phylum', '33634': 'clade',
            '2190': 'species', '2189': 'genus', '28890': 'phylum', '3384107': 'kingdom',
            '562': 'species', '561': 'genus', '1224': 'phylum', '3379134': 'kingdom',
        }
        cls.names = {
            '2759': 'Eukaryota', '2157': 'Archaea', '2': 'Bacteria',
            '2762': 'Cyanophora paradoxa', '2761': 'Cyanophora', '38254': 'Glaucocystophyceae',
            '3702': 'Arabidopsis thaliana', '3701': 'Arabidopsis', '35493': 'Streptophyta', '33090': 'Viridiplantae',
            '2806': 'Chondrus crispus', '2805': 'Chondrus', '2763': 'Rhodophyta',
            '44689': 'Dictyostelium discoideum', '44688': 'Dictyostelium', '2605435': 'Evosea', '554915': 'Amoebozoa',
            '5691': 'Trypanosoma brucei', '5690': 'Trypanosoma', '33682': 'Euglenozoa', '2611352': 'Discoba',
            '2850': 'Phaeodactylum tricornutum', '2849': 'Phaeodactylum', '2836': 'Bacillariophyta', '33634': 'Stramenopiles',
            '2190': 'Methanocaldococcus jannaschii', '2189': 'Methanocaldococcus', '28890': 'Euryarchaeota', '3384107': 'Methanobacteriati',
            '562': 'Escherichia coli', '561': 'Escherichia', '1224': 'Pseudomonadota', '3379134': 'Pseudomonadati',
        }

    def test_exact_3term_parity_across_caller_steps_buildtree_and_tree_labels(self):
        expected = {
            '2762': 'Glaucophyta--Glaucophyta--Cyanophora_paradoxa',
            '3702': 'Viridiplantae--Streptophyta--Arabidopsis_thaliana',
            '2806': 'Rhodophyta--Rhodophyta--Chondrus_crispus',
            '44689': 'Amoebozoa--Evosea--Dictyostelium_discoideum',
            '5691': 'Excavata--Euglenozoa--Trypanosoma_brucei',
            '2850': 'Chromalveolate--Stramenopiles--Phaeodactylum_tricornutum',
            '2190': 'Archaea--Euryarchaeota--Methanocaldococcus_jannaschii',
            '562': 'Bacteria--Pseudomonadota--Escherichia_coli',
        }
        for tid, exp in expected.items():
            a = cs.lineage_3term(tid, self.parent, self.rank, self.names)
            b = self.bt.lineage_3term(tid, self.parent, self.rank, self.names)
            c = tree_labels.lineage_3term(tid, self.parent, self.rank, self.names)
            self.assertEqual(a, exp, f'caller_steps mismatch for {tid}')
            self.assertEqual(b, exp, f'buildtree mismatch for {tid}')
            self.assertEqual(c, exp, f'tree_labels mismatch for {tid}')

    def test_member_artifacts_tree_projects_exact_and_legacy_glaucophyta_tips(self):
        rep_expected = 'Glaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_tig00020544_g10486.t1@@2762'
        mem_target = 'Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_AT1G01010.1@@3702'
        # Pre-dev19.11.2 tree on disk with legacy Eukaryota--NA prefix
        legacy_nwk = (
            '(Eukaryota--NA--Cyanophora_paradoxa.A001_tig00020544_g10486.t1@@2762:0.1,'
            'Bacteria--Cyanobacteria--Nostoc.b1@@103690:0.2);\n'
        )
        # 1) Representative self-projection rewrites legacy Eukaryota--NA -> Glaucophyta--Glaucophyta
        self_proj = member_artifacts.tree(legacy_nwk, rep_expected, rep_expected)
        self.assertIn(rep_expected + ':0.1', self_proj)
        self.assertNotIn('Eukaryota--NA--', self_proj)
        # 2) Sibling member projection succeeds without rebuilding the tree
        sib_proj = member_artifacts.tree(legacy_nwk, rep_expected, mem_target)
        self.assertIn(mem_target + ':0.1', sib_proj)
        self.assertNotIn('A001_tig00020544_g10486.t1', sib_proj)
        # 3) Ambiguous or absent tip still raises ValueError strictly
        bad_nwk = '(Bacteria--Proteobacteria--Ecoli.b1@@562:0.1,Bacteria--Proteobacteria--Ecoli.b2@@562:0.2);\n'
        with self.assertRaises(ValueError):
            member_artifacts.tree(bad_nwk, rep_expected, mem_target)


if __name__ == '__main__':
    unittest.main()
