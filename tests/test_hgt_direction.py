import importlib.machinery
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from lib.hgt_direction import (Taxonomy, analyze, parse_tree, assess_info_file,
                               append_direction_columns, EXTRA_COLUMNS)


def load_block(name):
    loader = importlib.machinery.SourceFileLoader('test_' + name, str(ROOT / 'blocks' / name))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


def taxonomy():
    parent = {'1': '1', '2': '1', '3': '2', '10': '3', '20': '3', '30': '2', '40': '1'}
    rank = {str(t): 'genus' for t in (10, 20, 30, 40)}
    rank['2'], rank['3'] = 'no rank', 'family'
    for t, p in [('101', '10'), ('102', '10'), ('103', '10'),
                 ('201', '20'), ('202', '20'), ('301', '30'), ('401', '40')]:
        parent[t], rank[t] = p, 'species'
    names = {t: 'Taxon_' + t for t in parent}
    return Taxonomy(parent, rank, names, merged={'999': '201'})


TRANSFER = '(o2@@401,(o1@@301,(a3@@103,(a1@@101,(a2@@102,(q@@201,b@@202)95)95)95)95)95);'
VERTICAL = '(o2@@401,(o1@@301,((a1@@101,(a2@@102,a3@@103)95)95,(q@@201,b@@202)95)95)95);'


def write_taxonomy(db, tx):
    td = db / 'routinedatabase' / 'taxdump'
    td.mkdir(parents=True)
    (td / 'nodes.dmp').write_text(''.join('%s\t|\t%s\t|\t%s\t|\n' %
        (t, p, tx.rank.get(t, 'no rank')) for t, p in tx.parent.items()))
    (td / 'names.dmp').write_text(''.join('%s\t|\t%s\t|\t\t|\tscientific name\t|\n' %
        (t, n) for t, n in tx.names.items()))
    (td / 'merged.dmp').write_text('999\t|\t201\t|\n')
    (td.parent / 'TimeLine.txt').write_text('x\tx\t10\t100\nx\tx\t20\t800\n')


class DirectionTests(unittest.TestCase):
    def test_known_incoming_and_outgoing(self):
        incoming = analyze(TRANSFER, 'q@@201', taxonomy())
        outgoing = analyze(TRANSFER, 'a2@@102', taxonomy())
        self.assertEqual(incoming['role'], 'asReceptor')
        self.assertEqual(outgoing['role'], 'asDonor')
        self.assertEqual(incoming['donor_taxid'], '10')
        self.assertEqual(incoming['receptor_taxid'], '20')
        self.assertNotEqual(outgoing['donor_representative'], 'a2@@102')

    def test_ambiguous_and_uninvolved_explanations_do_not_force_direction(self):
        r = analyze('((q@@201,a1@@101)95,(b@@202,a2@@102)95);', 'q@@201', taxonomy())
        self.assertEqual(r['role'], 'unresolved')
        self.assertTrue({'asDonor', 'asReceptor'}.issubset({s['role'] for s in r['scenarios']}))
        self.assertEqual(analyze(TRANSFER, 'o1@@301', taxonomy())['reason'],
                         'alternative_explanation_without_query_transfer')

    def test_family_fallback_and_overlapping_taxa(self):
        tx = taxonomy()
        tx.rank.update({'10': 'family', '20': 'family', '3': 'order'})
        self.assertEqual(tx.boundary('101'), '10')
        self.assertEqual(analyze(TRANSFER, 'q@@201', tx)['role'], 'asReceptor')
        r = analyze(TRANSFER.replace('a2@@102', 'a2@@10'), 'q@@201', tx)
        self.assertEqual(r['reason'], 'overlapping_taxon_labels')

    def test_fractional_cutoff_and_percent_cutoff_agree(self):
        for fractional, percent in [(0.7, 70), (0.99, 99)]:
            self.assertEqual(analyze(TRANSFER, 'q@@201', taxonomy(), cutoff=fractional),
                             analyze(TRANSFER, 'q@@201', taxonomy(), cutoff=percent))
        self.assertEqual(analyze(TRANSFER.replace('95', '20'), 'q@@201', taxonomy(), cutoff=0)['role'],
                         'unresolved')

    def test_ages_never_flip_direction(self):
        tx = taxonomy()
        before = analyze(TRANSFER, 'q@@201', tx)
        tx.ages = {'10': 100, '20': 800}
        after = analyze(TRANSFER, 'q@@201', tx)
        self.assertEqual(before, after)

    def test_serialized_root_is_not_used_as_evidence(self):
        rerooted = '((q@@201,b@@202)95,a2@@102,(a1@@101,(a3@@103,(o1@@301,o2@@401)95)95)95);'
        r = analyze(rerooted, 'q@@201', taxonomy())
        self.assertEqual(r['role'], 'asReceptor')
        self.assertEqual((r['donor_taxid'], r['receptor_taxid']), ('10', '20'))

    def test_soft_taxonomy_polytomy_allows_refinement(self):
        tx = taxonomy()
        # No reference grouping distinguishes these genera.
        tx.parent.update({'10': '1', '20': '1', '30': '1', '40': '1'})
        tx._paths.clear()
        r = analyze(TRANSFER, 'q@@201', tx)
        # The A genus constraint can still be violated. A fully soft skeleton
        # with distinct genera per species must allow every binary refinement.
        for t in ['101', '102', '103', '201', '202', '301', '401']:
            tx.parent[t], tx.rank[t] = '1', 'genus'
        tx._paths.clear()
        r = analyze(TRANSFER, 'q@@201', tx)
        self.assertEqual(r['status'], 'taxonomy_compatible')
        self.assertEqual(r['role'], 'unresolved')

    def test_vertical_tree_is_not_forced_to_hgt(self):
        self.assertEqual(analyze(VERTICAL, 'q@@201', taxonomy())['status'], 'taxonomy_compatible')

    def test_weak_edges_and_missing_support_do_not_resolve_direction(self):
        for tree in [TRANSFER.replace('95', '20'), TRANSFER.replace('95', '')]:
            self.assertEqual(analyze(tree, 'q@@201', taxonomy())['role'], 'unresolved')

    def test_copy_ambiguity_unknown_taxid_and_leaf_limit(self):
        self.assertEqual(analyze(TRANSFER.replace('a1@@101', 'a1@@201'), 'q@@201', taxonomy())['reason'],
                         'nonmonophyletic_copies_per_taxon')
        self.assertIn('unknown_taxid', analyze(TRANSFER.replace('@@202', '@@999999'),
                                               'q@@201', taxonomy())['reason'])
        self.assertEqual(analyze(TRANSFER, 'q@@201', taxonomy(), max_leaves=5)['reason'],
                         'exact_screen_leaf_limit_exceeded')

    def test_merged_ids_and_no_rank_nodes(self):
        tx = taxonomy()
        self.assertEqual(tx.canonical('999'), '201')
        r = analyze(TRANSFER.replace('q@@201', 'q@@999'), 'q@@999', tx)
        self.assertEqual(r['role'], 'asReceptor')
        self.assertIn(')t2', r['reference_newick'])

    def test_age_bounds_not_child_average_or_parent_substitution(self):
        tx = taxonomy()
        tx.ages = {'3': 600, '101': 100, '102': 200}
        info = tx.age_info('10')
        self.assertEqual(info, dict(exact_mya=None, lower_mya=200, upper_mya=600, source='bounded'))
        tx.ages['10'] = 150
        self.assertEqual(tx.age_info('10')['source'], 'inconsistent')

    def test_cycles_and_newick_quoting(self):
        tx = taxonomy(); tx.parent['10'] = '101'
        self.assertIn('invalid_taxonomy_path', analyze(TRANSFER, 'q@@201', tx)['reason'])
        nodes, _ = parse_tree("('a,b@@101':0.2,'O''Brien@@201':.1)[comment];")
        self.assertIn("O'Brien@@201", [n['name'] for n in nodes])

    def test_readable_tree_taxonomy_spaces_and_embedded_quotes(self):
        # Actual readable-tree format from archived HGTstart runs.
        name = "Bacteria--Candidatus Cloacimonadota--Strain_'CF-1'.protein@@101"
        text = "(\n  " + name + ":0.2, 'a,b@@201':0.3\n);"
        nodes, _ = parse_tree(text)
        self.assertEqual([n['name'] for n in nodes if not n['children']], [name, 'a,b@@201'])
        altered = TRANSFER.replace('a1@@101', name)
        self.assertEqual(analyze(altered, 'q@@201', taxonomy())['role'], 'asReceptor')

    def test_ncbi_name_brackets_are_not_newick_comments(self):
        name = 'Bacteria--Cyanobacteriota--[Scytonema_hofmanni]_UTEX.n_1@@101'
        tree = '(' + name + ':0.1[&note=test],[Clostridium]_sp@@201:0.2)95[comment];'
        nodes, _ = parse_tree(tree)
        self.assertEqual([n['name'] for n in nodes if not n['children']],
                         [name, '[Clostridium]_sp@@201'])

    def test_comments_before_leaf_labels_are_ignored(self):
        nodes, _ = parse_tree('([&note=x]q@@201:0.1,[comment]a@@101:0.2)95;')
        self.assertEqual([n['name'] for n in nodes if not n['children']], ['q@@201', 'a@@101'])

    def test_same_taxid_copies_collapse_and_preserve_query(self):
        duplicated = TRANSFER.replace('q@@201', '(copy@@201,q@@201)95')
        r = analyze(duplicated, 'q@@201', taxonomy())
        self.assertEqual(r['role'], 'asReceptor')
        self.assertEqual(r['donor_taxid'], '10')
        s = r['gene_tree_simplification']
        self.assertEqual((s['original_leaf_count'], s['simplified_leaf_count']), (8, 7))
        self.assertEqual(s['collapsed_groups'][0]['representative'], 'q@@201')
        self.assertEqual(s['collapsed_groups'][0]['original_copies'], ['copy@@201', 'q@@201'])
        self.assertNotIn('copy@@201', r['simplified_gene_newick'])

    def test_collapse_does_not_depend_on_serialization_root(self):
        rerooted = '(q@@201,copy@@201,(b@@202,(a2@@102,(a1@@101,(a3@@103,(o1@@301,o2@@401)95)95)95)95)95);'
        r = analyze(rerooted, 'q@@201', taxonomy())
        self.assertEqual(r['role'], 'asReceptor')
        self.assertEqual(r['gene_tree_simplification']['collapsed_copy_count'], 1)

    def test_nested_copies_and_duplicate_labels_are_not_automatic_failures(self):
        duplicated = TRANSFER.replace('q@@201', '(q@@201,(q@@201,copy@@201)95)95')
        r = analyze(duplicated, 'q@@201', taxonomy())
        self.assertEqual(r['role'], 'asReceptor')
        self.assertEqual(r['gene_tree_simplification']['collapsed_copy_count'], 2)

    def test_copy_after_serialization_root_is_safe_to_collapse(self):
        # The final root-side copy has a higher node ID than its new neighbor
        # after unrooting. Collapsing it must not revisit a deleted graph node.
        tree = '((q@@201,(b@@202,(a2@@102,(a1@@101,(a3@@103,(o1@@301,o2@@401)95)95)95)95)95)95,zzcopy@@201);'
        result = analyze(tree, 'q@@201', taxonomy())
        self.assertEqual(result['role'], 'asReceptor')
        self.assertEqual(result['gene_tree_simplification']['collapsed_copy_count'], 1)
        self.assertEqual(result['gene_tree_simplification']['collapsed_groups'][0]['representative'], 'q@@201')

    def test_copy_collapse_keeps_polytomy_unresolved(self):
        tx = taxonomy()
        r = analyze('(q@@201,copy@@201,a@@101,b@@301,c@@401);', 'q@@201', tx)
        self.assertEqual(r['gene_tree_simplification']['simplified_leaf_count'], 4)
        self.assertEqual(r['role'], 'unresolved')
        nodes, root = parse_tree(r['simplified_gene_newick'])
        self.assertEqual(len(nodes[root]['children']), 4)

    def test_leaf_limit_applies_after_copy_collapse(self):
        copies = '(' + ','.join(['q@@201'] + ['c%d@@201' % i for i in range(100)]) + ')95'
        r = analyze(TRANSFER.replace('q@@201', copies), 'q@@201', taxonomy())
        self.assertEqual(r['role'], 'asReceptor')
        self.assertEqual(r['gene_tree_simplification']['original_leaf_count'], 107)
        self.assertEqual(r['gene_tree_simplification']['simplified_leaf_count'], 7)

    def test_one_taxon_tree_is_safe_after_collapse(self):
        r = analyze('(q@@201,(a@@201,b@@201)95);', 'q@@201', taxonomy())
        self.assertEqual(r['gene_tree_simplification']['simplified_leaf_count'], 1)
        self.assertEqual(r['reason'], 'insufficient_taxon_sampling')


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)
        self.db, self.work = self.base / 'db', self.base / 'work'
        self.work.mkdir()
        write_taxonomy(self.db, taxonomy())
        (self.work / 'treedir').mkdir()
        (self.work / 'treedir' / 'n__1@@201.treefile').write_text(TRANSFER)
        (self.work / 'Query_sequences_id.txt').write_text('n__1@@201\tq@@201\tquery\tproteins.faa\n')
        self.info = self.work / 'HGT_work.info.txt'
        self.header = '#GeneName\trole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMMSH_OUT\tMMSH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n'
        self.info.write_text(self.header + 'q@@201\tasDonor\twrong\t999\twrong\t1\ta2@@102\tq@@201,b@@202\t3(90)\t4(90)\t5(90)\t1\n')

    def tearDown(self):
        self.tmp.cleanup()

    def test_actual_global_entry_and_column_integrity(self):
        infer = load_block('inferHGT')
        # The real adapter must execute before annotation, not only in the
        # unused inlined Python process_tree function.
        infer._build_hgt_info_from_nestedin13(str(self.work), str(self.work), str(self.db), cutoff=70)
        row = self.info.read_text().splitlines()[1].split('\t')
        self.assertEqual(row[1:6], ['asReceptor', 'Taxon_10', '100.0', 'Taxon_20', '800.0'])
        self.assertEqual(row[8:12], ['3(90)', '4(90)', '5(90)', '1'])
        ann = self.work / 'HGT_work.info.annotation.txt'
        self.assertEqual(len(ann.read_text().splitlines()[1].split('\t')), 21)
        result = infer.run_hgt_filter(str(self.work), str(self.work), dbpath=str(self.db), nofilter=True, singleseq=True)
        final = self.work / 'HGT_final_info.txt'
        rows = final.read_text().splitlines()
        names, values = rows[0].lstrip('#').split('\t'), rows[1].split('\t')
        self.assertEqual(len(names), len(values))
        data = dict(zip(names, values))
        self.assertEqual(data['DirectionStatus'], 'topology_supported')
        self.assertEqual(data['AI(CHE)'], '3(90)')
        self.assertEqual(data['timeHGT'], 'NA')
        append_direction_columns(final, self.work)
        self.assertEqual(final.read_text().splitlines(), rows)

    def test_unknown_direction_retains_candidate_and_removes_arrow(self):
        (self.work / 'treedir' / 'n__1@@201.treefile').write_text(VERTICAL)
        infer = load_block('inferHGT')
        infer._build_hgt_info_from_nestedin13(str(self.work), str(self.work), str(self.db))
        infer.run_hgt_filter(str(self.work), str(self.work), dbpath=str(self.db), nofilter=True, singleseq=True)
        rows = (self.work / 'HGT_final_info.txt').read_text().splitlines()
        names, values = rows[0].lstrip('#').split('\t'), rows[1].split('\t')
        self.assertEqual(values[names.index('Role')], 'unresolved')
        self.assertEqual((self.work / 'HGTids.txt').read_text(), 'query\n')
        viz = load_block('visualization')
        _, summary, _ = viz._summary_rows(names, [values])
        self.assertNotIn('&rarr;', summary[0][2])
        self.assertIn('unresolved', summary[0][2])

    def test_db_facade_preserves_legacy_candidate_engine_inputs(self):
        infer = load_block('inferHGT')
        original = (self.db / 'routinedatabase' / 'TimeLine.txt').read_bytes()
        facade = Path(infer._nested_dbpath(str(self.db), str(self.work)))
        self.assertEqual((facade / 'TimeLine.txt').read_bytes(), original)
        self.assertTrue((facade / 'taxonomy' / 'nodes.dmp').is_file())
        self.assertEqual((self.db / 'routinedatabase' / 'TimeLine.txt').read_bytes(), original)
        self.assertEqual(infer._nested_dbpath(str(self.db), str(self.work)), str(facade))

    def test_filtered_path_and_per_species_evidence(self):
        infer = load_block('inferHGT')
        infer._build_hgt_info_from_nestedin13(str(self.work), str(self.work), str(self.db))
        gff = self.work / 'genes.gff3'
        gff.write_text(''.join('chr1\ttest\tCDS\t%d\t%d\t.\t+\t0\tID=cds_%s;protein_id=%s\n' %
                              (i * 100 + 1, i * 100 + 90, name, name)
                              for i, name in enumerate(['upstream', 'query', 'downstream'])))
        nodes = self.db / 'routinedatabase/taxdump/nodes.dmp'
        nodes.write_text(nodes.read_text().replace('2\t|\t1\t|\tno rank', '2\t|\t1\t|\tsuperkingdom'))
        files = self.work / 'filesdir'
        files.mkdir(exist_ok=True)
        with (self.work / 'Query_sequences_id.txt').open('a') as stream:
            for i, gene in enumerate(('upstream', 'downstream'), 2):
                nid = f'n__{i}@@201'
                stream.write(f'{nid}\t{gene}@@201\t{gene}\tproteins.faa\n')
                (files / (nid + '_2refseq_merged')).write_text('>ref_n__9@@202\n Score = 100 bits\n')
        infer.run_hgt_filter(str(self.work), str(self.work), dbpath=str(self.db),
                             gff_file=str(gff), singleseq=True)
        rows = (self.work / 'HGT_final_info.txt').read_text().splitlines()
        data = dict(zip(rows[0].lstrip('#').split('\t'), rows[1].split('\t')))
        self.assertEqual(data['DirectionStatus'], 'topology_supported')
        from lib.caller_steps import distribute_results
        distribute_results(SimpleNamespace(workdir=str(self.work), fls=['proteins.faa'],
                                                hid_species={'query': 'proteins'}))
        for col in ('ReferenceTree', 'DirectionEvidence', 'GeneTreeSimplified'):
            self.assertEqual((self.work / data[col]).read_bytes(),
                             (self.work / 'proteins_dir' / data[col]).read_bytes())

    def test_rerun_preserves_original_candidate_and_hides_stale_reference(self):
        original = self.info.read_text()
        assess_info_file(self.info, str(self.work), str(self.work), str(self.db))
        assess_info_file(self.info, str(self.work), str(self.work), str(self.db))
        self.assertEqual(self.info.with_suffix('.nested_candidates.txt').read_text(), original)
        (self.work / 'treedir' / 'n__1@@201.treefile').write_text('(broken')
        assess_info_file(self.info, str(self.work), str(self.work), str(self.db))
        rows = (self.work / 'HGT_direction_info.tsv').read_text().splitlines()
        data = dict(zip(rows[0].split('\t'), rows[1].split('\t')))
        self.assertEqual(data['ReferenceTree'], 'NA')

    def test_gtdb_uses_assessed_donor_and_actual_phylum_position(self):
        from lib.gtdb_convert import add_gtdb_donor_column
        final = self.work / 'HGT_final_info.txt'
        final.write_text('#DonorNode\tMSMH_OUT\tDirectionMethod\tDonorTaxid\tDirectionEvidence\n'
                         'Bacteria.Kingdom.Phy.Genus\twrong@@201\tncbi-single-transfer-v1\t10\tHGT_direction/test.json\n')
        evidence_dir = self.work / 'HGT_direction'; evidence_dir.mkdir()
        (evidence_dir / 'test.json').write_text(json.dumps({'reference_nodes': {'3': {'rank': 'phylum', 'name': 'Phy'}}}))
        mapping = self.work / 'gtdb.tsv'
        mapping.write_text('ncbi_taxid\tgtdb_phylum\n201\tWrong\n10\tRight\n')
        self.assertEqual(add_gtdb_donor_column(str(final), str(mapping)), (1, 1))
        self.assertEqual(final.read_text().splitlines()[1].split('\t')[-1], 'Bacteria.Kingdom.Right.Genus')

    def test_codon_comparison_uses_first_outside_homolog_across_roles(self):
        codon = load_block('codonUsage')
        final = self.work / 'HGT_final_info.txt'
        final.write_text('#Shortname\tRole\tMSMH_OUT\tMSMH_IN\tDonorRepresentative\n'
                         'one\tunresolved\toutside@@101,other@@102\tinside@@201\tNA\n'
                         'two\tasDonor\toutside@@103\tinside@@201\tdonor@@201\n'
                         'three\tasReceptor\tNA\tinside@@201\tdonor@@101\n')
        self.assertEqual(codon.parse_mmsh_from_hgt_info(str(final)),
                         {'one': 'outside@@101', 'two': 'outside@@103'})

    def test_timehgt_skips_taxonomic_dates_without_requiring_treepl(self):
        final = self.work / 'HGT_final_info.txt'
        final.write_text('#GeneName\tShortname\tRole\tDonorNode\tDNtime\tReceptorNode\tRNtime\ttimeHGT\tDirectionMethod\nq@@201\tquery\tasReceptor\tA\t100\tB\t800\t123\tncbi-single-transfer-v1\n')
        run = subprocess.run([sys.executable, str(ROOT / 'blocks' / 'timeHGT'), '-dbpath', str(self.db),
                              '-pp', str(self.work)], text=True, capture_output=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn('not independent HGT calibrations', (self.work / 'HGT_time_skipped.tsv').read_text())
        self.assertEqual(final.read_text().splitlines()[1].split('\t')[7], 'NA')

    def test_missing_and_invalid_tree_are_audited(self):
        (self.work / 'treedir' / 'n__1@@201.treefile').write_text('(broken')
        assess_info_file(self.info, str(self.work), str(self.work), str(self.db))
        self.assertEqual(self.info.read_text().splitlines()[1].split('\t')[1], 'unresolved')
        audit = next((self.work / 'HGT_direction').glob('*.json'))
        self.assertIn('invalid_gene_tree', json.loads(audit.read_text())['reason'])


if __name__ == '__main__':
    unittest.main()
