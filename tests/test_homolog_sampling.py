"""Species-first, deterministic homolog sampling with strict local quotas."""
import collections
import importlib.machinery
import importlib.util
from pathlib import Path
import random
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
LOADER = importlib.machinery.SourceFileLoader('homolog_sampling_buildtree', str(ROOT / 'blocks' / 'buildtree'))
SPEC = importlib.util.spec_from_loader(LOADER.name, LOADER)
bt = importlib.util.module_from_spec(SPEC)
LOADER.exec_module(bt)


def annotation():
    parent = {'1': '1', '2': '1', '10': '2', '20': '2',
              '11': '10', '12': '10', '21': '20', '22': '20'}
    rank = {'1': 'no rank', '2': 'superkingdom', '10': 'phylum', '20': 'phylum',
            '11': 'class', '12': 'class', '21': 'class', '22': 'class'}
    for group in ('11', '12', '21', '22'):
        for suffix in ('1', '2', '3'):
            taxid = group + suffix
            parent[taxid] = group
            rank[taxid] = 'species'
    parent.update({'1111': '111', '1112': '111'})
    rank.update({'1111': 'strain', '1112': 'subspecies'})
    names = {node: 'Taxon_' + node for node in parent}
    return parent, rank, names


def hit(nid, taxid, score=100, evalue='1e-20', identity=0.5):
    # First nine fields retain the established buildtree ABI.
    return f'{nid}@@{taxid}\t300\tquery@@999\t300\t150\t300\t{identity}\t1.0\t1.0\t{evalue}\t{score}'


class HomologSamplingTests(unittest.TestCase):
    def setUp(self):
        self.parent, self.rank, self.names = annotation()
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def select(self, rows, total=250, phylum=100, class_n=50, species=10):
        return bt.pick(rows, total, phylum, class_n, species,
                       self.parent, self.rank, self.names)

    def taxa(self, line):
        return bt.sampling_taxa(line.split('\t', 1)[0], self.parent, self.rank, self.names)

    def ids(self, rows):
        return [row.split('\t', 1)[0] for row in rows]

    def add_species(self, taxid, parent):
        self.parent[str(taxid)] = str(parent)
        self.rank[str(taxid)] = 'species'
        self.names[str(taxid)] = 'Species_' + str(taxid)

    def test_one_best_per_species_before_any_second_copy(self):
        rows = [hit(f'n_{species}_{copy}', species, score=1000 - copy * 100 - int(species))
                for species in ('111', '112', '121', '211', '212', '221')
                for copy in range(3)]
        result = self.select(rows, total=7)
        self.assertEqual(len(result), 7)
        first_round = [self.taxa(row)['species'] for row in result[:6]]
        self.assertEqual(len(set(first_round)), 6)
        for row in result[:6]:
            self.assertIn('_0@@', row)
        self.assertEqual(max(collections.Counter(self.taxa(r)['species'] for r in result).values()), 2)

    def test_partial_round_covers_phyla_then_classes(self):
        rows = [hit(f'dominant_{species}_{copy}', species, score=1000 - copy)
                for species in ('111', '112', '113') for copy in range(4)]
        rows += [hit('other_class_a', '121', 500), hit('distant_b', '211', 200),
                 hit('distant_c', '221', 100)]
        result = self.select(rows, total=4)
        self.assertEqual(len(result), 4)
        self.assertEqual(len({self.taxa(r)['upper'] for r in result[:2]}), 2)
        self.assertEqual(len({self.taxa(r)['class'] for r in result}), 4)
        self.assertEqual(len({self.taxa(r)['species'] for r in result}), 4)

    def test_local_cap_does_not_stop_other_phylum(self):
        rows = [hit('a' + species, species, 1000) for species in ('111', '112', '121', '122')]
        rows += [hit('b' + species, species, 100) for species in ('211', '212', '221', '222')]
        result = self.select(rows, total=20, phylum=2, class_n=10, species=1)
        upper = collections.Counter(self.taxa(r)['upper'] for r in result)
        self.assertEqual(len(result), 4)
        self.assertEqual(sorted(upper.values()), [2, 2])

    def test_saturated_class_keeps_other_classes_active(self):
        rows = [hit('n' + t, t, 1000 - int(t))
                for t in ('111', '112', '121', '122', '211', '212', '221', '222')]
        result = self.select(rows, total=10, phylum=10, class_n=1, species=1)
        self.assertEqual(len(result), 4)
        self.assertEqual(len({self.taxa(r)['class'] for r in result}), 4)

    def test_all_caps_apply_from_first_pick_without_residual_bypass(self):
        same_species = [hit(f'n{i}', '111', 1000 - i) for i in range(20)]
        self.assertEqual(len(self.select(same_species, total=10, species=1)), 1)
        same_class = [hit(f'n{species}', species) for species in ('111', '112', '113')]
        self.assertEqual(len(self.select(same_class, total=10, class_n=1)), 1)
        same_phylum = [hit(f'n{species}', species) for species in ('111', '112', '121', '122')]
        self.assertEqual(len(self.select(same_phylum, total=10, phylum=1)), 1)
        many = same_phylum + [hit('other', '211')]
        self.assertEqual(len(self.select(many, total=1)), 1)

    def test_strains_share_their_species_quota(self):
        rows = [hit('strain_a', '1111', 90), hit('strain_b', '1112', 100), hit('species', '111', 80)]
        result = self.select(rows, total=10, species=1)
        self.assertEqual(self.ids(result), ['strain_b@@1112'])
        self.assertEqual(self.taxa(rows[0])['species'], self.taxa(rows[2])['species'])

    def test_missing_class_skips_class_cap(self):
        for taxid in ('130', '131', '132', '133'):
            self.add_species(taxid, '10')
        rows = [hit('n' + taxid, taxid) for taxid in ('130', '131', '132', '133')]
        self.assertIsNone(self.taxa(rows[0])['class'])
        result = self.select(rows, total=10, phylum=3, class_n=1, species=1)
        self.assertEqual(len(result), 3)

    def test_missing_phylum_uses_separate_kingdom_caps(self):
        for kingdom in ('30', '40'):
            self.parent[kingdom], self.rank[kingdom], self.names[kingdom] = '2', 'kingdom', 'Kingdom_' + kingdom
            for suffix in ('1', '2', '3'):
                self.add_species(kingdom + suffix, kingdom)
        rows = [hit('n' + t, t) for t in ('301', '302', '303', '401', '402', '403')]
        result = self.select(rows, total=10, phylum=2, class_n=1, species=1)
        self.assertEqual(len(result), 4)
        self.assertEqual(sorted(collections.Counter(self.taxa(r)['upper'] for r in result).values()), [2, 2])
        self.assertNotEqual(self.taxa(rows[0])['upper'], self.taxa(rows[-1])['upper'])

    def test_missing_kingdom_uses_domain_or_superkingdom(self):
        for rank_name in ('superkingdom', 'domain'):
            with self.subTest(rank=rank_name):
                self.rank['2'] = rank_name
                for taxid in ('230', '231', '232'):
                    self.add_species(taxid, '2')
                rows = [hit('n' + t, t) for t in ('230', '231', '232')]
                self.assertIsNotNone(self.taxa(rows[0])['upper'])
                self.assertEqual(len(self.select(rows, total=10, phylum=2, class_n=1, species=1)), 2)

    def test_completely_missing_rank_does_not_create_na_quota(self):
        rows = [hit(f'n{i}', 9000 + i) for i in range(5)]
        for row in rows:
            taxon = self.taxa(row)
            self.assertIsNone(taxon['class'])
            self.assertIsNone(taxon['upper'])
        result = self.select(rows, total=5, phylum=1, class_n=1, species=1)
        self.assertEqual(len(result), 5)
        self.assertEqual(len({self.taxa(r)['species'] for r in result}), 5)

    def test_taxonomy_ids_not_homonymous_names_define_caps(self):
        self.names['10'] = self.names['20'] = 'Same_phylum_name'
        self.names['11'] = self.names['21'] = 'Same_class_name'
        self.names['111'] = self.names['211'] = 'Same_species_name'
        result = self.select([hit('first', '111'), hit('second', '211')], total=10,
                             phylum=1, class_n=1, species=1)
        self.assertEqual(len(result), 2)

    def test_cross_bucket_tie_is_independent_of_evalue(self):
        common = (1, 10, 10, 10, self.parent, self.rank, self.names)
        for e_a, e_b in [('1e-50','1e-20'), ('1e-20','1e-50')]:
            a = hit('a', '111', score=200, evalue=e_a)
            b = hit('b', '111', score=200, evalue=e_b)
            self.assertEqual(bt.pick([b,a], *common, cross_database=True), [a])

    def test_best_bitscore_beats_identity_and_evalue_breaks_score_ties(self):
        low_identity = hit('low_identity', '111', score=200, identity=0.2, evalue='1e-10')
        high_identity = hit('high_identity', '111', score=100, identity=0.99, evalue='1e-100')
        self.assertEqual(self.ids(self.select([high_identity, low_identity], total=1)), ['low_identity@@111'])
        worse_e = hit('a_worse_e', '111', score=200, evalue='1e-20')
        better_e = hit('z_better_e', '111', score=200, evalue='1e-30')
        self.assertEqual(self.ids(self.select([worse_e, better_e], total=1)), ['z_better_e@@111'])

    def test_duplicate_hsp_keeps_best_quality_and_counts_once(self):
        inferior = hit('same', '111', score=50, identity=0.99)
        superior = hit('same', '111', score=100, identity=0.3)
        other = hit('other', '112', score=90)
        self.assertEqual(bt.dedup_by_nid([inferior, superior]), [superior])
        self.assertEqual(bt.dedup_by_nid([superior, inferior]), [superior])
        result = self.select([inferior, other, superior], total=10)
        self.assertEqual(len(result), 2)
        self.assertIn(superior, result)

    def test_score_ties_have_deterministic_nid_order_and_shuffle_invariance(self):
        same = [hit('z', '111'), hit('a', '111')]
        self.assertEqual(self.ids(self.select(same, total=1)), ['a@@111'])
        rows = [hit(f'n{t}_{i}', t, score=100, evalue='0')
                for t in ('111', '112', '121', '211', '212', '221') for i in range(2)]
        expected = self.ids(self.select(rows, total=9))
        for seed in range(10):
            shuffled = list(rows)
            random.Random(seed).shuffle(shuffled)
            self.assertEqual(self.ids(self.select(shuffled, total=9)), expected)

    def test_invalid_scores_fail_instead_of_using_identity(self):
        for value in ('nan', 'inf', '-1', 'not-a-score'):
            with self.subTest(score=value):
                with self.assertRaises(ValueError):
                    bt.hit_quality(hit('n', '111', score=value))
            with self.subTest(evalue=value):
                with self.assertRaises(ValueError):
                    bt.hit_quality(hit('n', '111', evalue=value))
        with self.assertRaises(ValueError):
            bt.hit_quality('\t'.join(hit('n', '111').split('\t')[:9]))

    def test_merged_taxid_alias_obeys_current_species_cap(self):
        self.parent['9999'] = '111'
        rows = [hit('alias', '9999', 200), hit('current', '111', 100)]
        self.assertEqual(self.taxa(rows[0])['species'], self.taxa(rows[1])['species'])
        self.assertEqual(self.ids(self.select(rows, total=10, species=1)), ['alias@@9999'])

    def test_converters_preserve_first_nine_fields_and_append_scores(self):
        path = Path(self.tmp.name) / 'diamond.tsv'
        path.write_text('q\t300\ts@@111\t300\t50\t300\t1e-80\t250\n')
        fields = bt.diamond_to_info(str(path))[0].split('\t')
        self.assertEqual(fields[:7], ['s@@111', '300', 'q', '300', '150', '300', '0.5'])
        self.assertEqual(len(fields), 11)
        self.assertEqual((float(fields[9]), float(fields[10])), (1e-80, 250))
        path.write_text('q\ts@@111\t0.5\t300\t0\t0\t1\t300\t1\t300\t1e-90\t260\t300\t300\n')
        fields = bt.mmseqs_tab_to_info(str(path))[0].split('\t')
        self.assertEqual(fields[:7], ['s@@111', '300', 'q', '300', '150', '300', '0.5'])
        self.assertEqual(len(fields), 11)
        self.assertEqual((float(fields[9]), float(fields[10])), (1e-90, 260))


if __name__ == '__main__':
    unittest.main()
