"""Root-preserving TimeLine calibration and recipient-stem dating regressions."""
import csv
import importlib.machinery
import importlib.util
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from lib.hgt_direction import Taxonomy

loader = importlib.machinery.SourceFileLoader('timehgt_under_test', str(ROOT / 'blocks/timeHGT'))
spec = importlib.util.spec_from_loader(loader.name, loader)
TIME = importlib.util.module_from_spec(spec)
loader.exec_module(TIME)

TREE = "('Out@@401':6,((D1@@101:1,D2@@102:1)95:1,('q@@201':1,'R@@202':1)95:1)95:4);"


def taxonomy():
    return Taxonomy(parent={'1':'1', '2':'1', '10':'2', '20':'2', '40':'1',
                            '101':'10', '102':'10', '201':'20', '202':'20', '401':'40'},
                    rank={'10':'genus', '20':'genus', '40':'genus',
                          '101':'species', '102':'species', '201':'species',
                          '202':'species', '401':'species'}, merged={'999':'201'})


def distances(root):
    _, parents, nodes = TIME.tree_index(root)
    leaves = [node for node in nodes if not node['children']]
    result = {}
    for leaf in leaves:
        ancestors, current, depth = {}, leaf, 0.0
        while True:
            ancestors[id(current)] = depth
            if id(current) not in parents:
                break
            depth += current['length'] or 0
            current = parents[id(current)]
        for other in leaves:
            current, depth = other, 0.0
            while id(current) not in ancestors:
                depth += current['length'] or 0
                current = parents[id(current)]
            result[(leaf['name'], other['name'])] = depth + ancestors[id(current)]
    return result


class TimeHGTTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.base = Path(self.temporary.name)
        self.work = self.base / 'run with spaces'
        (self.work / 'HGT_direction').mkdir(parents=True)
        (self.work / 'filesdir').mkdir()
        self.db = self.base / 'db'
        self.tx = taxonomy()
        td = self.db / 'routinedatabase' / 'taxdump'
        td.mkdir(parents=True)
        (td / 'nodes.dmp').write_text(''.join('%s\t|\t%s\t|\t%s\t|\n' %
            (tid, parent, self.tx.rank.get(tid, 'no rank')) for tid, parent in self.tx.parent.items()))
        (td / 'merged.dmp').write_text('999\t|\t201\t|\n')
        self.timeline_path = td.parent / 'TimeLine.txt'
        self.timeline_path.write_text('#rank\tname\ttaxonid\ttimeMYA\ngenus\tDonor\t10\t100\tsourceA\ngenus\tRecipient\t20\t80\tsourceB\n')
        self.timeline, _ = TIME.load_timeline(self.timeline_path, self.tx)
        self.rooted = self.work / 'HGT_direction/native.rooted.nwk'
        self.rooted.write_text(TREE)
        self.event = {'GeneName':'q@@201', 'Shortname':'q', 'Role':'asReceptor',
                      'DirectionMethod':'native-rooted-nesting-v1', 'DirectionStatus':'conditional',
                      'DonorTaxid':'10', 'ReceptorTaxid':'20', 'RootStatus':'outgroup',
                      'RootScenarios':'1', 'RootedTree':'HGT_direction/native.rooted.nwk',
                      'DNtime':'100', 'RNtime':'80', 'timeHGT':'NA', 'NodeLevel':'1'}
        self.qid = self.work / 'Query_sequences_id.txt'
        self.qid.write_text('n__1@@201\tq@@201\tq\tproteins.fa\n')
        self.alignment = self.work / 'filesdir/n__1@@201.phy.txt'
        self.alignment.write_text('5 12\n' + ''.join('%s %s\n' % (tip, 'A'*12)
             for tip in ('Out@@401', 'D1@@101', 'D2@@102', 'n__1@@201', 'R@@202')))

    def prepare(self, event=None):
        return TIME.prepare_event(event or self.event, self.work, self.tx, self.timeline)

    def test_native_roundtrip_preserves_root_and_all_pairwise_lengths(self):
        text = "('A [strain]@@101':0.1234567890123456,('B,O''Brien@@102':.7,q@@201:2.3)0.99:4.5);"
        root, _ = TIME.parse_newick(text)
        labels = {name: name for name in TIME.tree_index(root)[0][id(root)]}
        # Safe labels used in production have no punctuation.
        safe = {name:'tip%d' % i for i, name in enumerate(labels)}
        rewritten = TIME.rooted_newick(root, safe)
        copied, _ = TIME.parse_newick(rewritten)
        before = {(safe[a], safe[b]): length for (a,b), length in distances(root).items()}
        self.assertEqual(before, distances(copied))
        self.assertEqual(len(root['children']), len(copied['children']))
        self.assertIn(':0.12345678901234559', rewritten)

    def test_invalid_or_missing_branch_lengths_are_rejected(self):
        for value in ('nan', 'inf', '-1'):
            with self.subTest(value=value), self.assertRaises(TIME.DatingError):
                TIME.parse_newick('(a:%s,b:1);' % value)
        root, _ = TIME.parse_newick('(a,b:1);')
        with self.assertRaisesRegex(TIME.DatingError, 'missing branch'):
            TIME.rooted_newick(root, {'a':'a', 'b':'b'})

    def test_timeline_excludes_invalid_ages_and_all_conflicting_duplicate_rows(self):
        self.timeline_path.write_text('genus\tA\t10\t-1\ngenus\tB\t20\tNA\ngenus\tC\t40\tnan\n')
        entries, rejected = TIME.load_timeline(self.timeline_path, self.tx)
        self.assertEqual(entries, {})
        self.assertEqual(len(rejected), 2)
        self.timeline_path.write_text('genus\tA\t10\t10\ngenus\tA\t10\t20\ngenus\tB\t20\t80\n')
        entries, rejected = TIME.load_timeline(self.timeline_path, self.tx)
        self.assertEqual(set(entries), {'20'})
        self.assertEqual([row['age_mya'] for row in rejected], [10, 20])
        self.assertEqual([row['line'] for row in rejected], [1, 2])
        self.assertTrue(all(row['canonical_taxid'] == row['raw_taxid'] == '10' for row in rejected))
        self.assertTrue(all('conflicting' in row['reason'] for row in rejected))

    def test_merged_taxid_age_conflicts_exclude_every_alias_source(self):
        self.tx.merged['888'] = '10'
        self.timeline_path.write_text('genus\tOldA\t888\t10\tsourceA\ngenus\tA\t10\t20\tsourceB\n'
                                      'genus\tOldA\t888\t10\tsourceC\ngenus\tB\t20\t80\n')
        entries, rejected = TIME.load_timeline(self.timeline_path, self.tx)
        self.assertEqual(set(entries), {'20'})
        self.assertEqual([row['raw_taxid'] for row in rejected], ['888', '10', '888'])
        self.assertEqual([row['canonical_taxid'] for row in rejected], ['10'] * 3)
        self.assertEqual([row['line'] for row in rejected], [1, 2, 3])
        self.assertEqual([row['age_mya'] for row in rejected], [10, 20, 10])
        self.assertEqual(rejected[0]['raw_line'], 'genus\tOldA\t888\t10\tsourceA')

    def test_equal_age_aliases_share_one_anchor_and_preserve_sources(self):
        self.tx.merged['888'] = '10'
        self.timeline_path.write_text('genus\tOldA\t888\t100\tsourceA\ngenus\tA\t10\t100\tsourceB\n')
        entries, rejected = TIME.load_timeline(self.timeline_path, self.tx)
        self.assertEqual(set(entries), {'10'})
        self.assertEqual(rejected, [])
        self.assertEqual(entries['10']['age_mya'], 100)
        self.assertEqual([row['raw_taxid'] for row in entries['10']['source_records']], ['888', '10'])
        self.assertEqual([row['source_tag'] for row in entries['10']['source_records']], ['sourceA', 'sourceB'])

    def test_actual_alignment_length_and_two_exact_crown_anchors(self):
        prepared = self.prepare()
        self.assertEqual(prepared['sites'], 12)
        self.assertEqual(prepared['alignment'], str(self.alignment.resolve()))
        self.assertEqual({row['taxid'] for row in prepared['accepted']}, {'10', '20'})
        self.assertEqual(prepared['site_source'], 'observed_alignment')
        self.assertEqual(prepared['annotated'][0][id(prepared['branch'][0])], {'q@@201', 'R@@202'})

    def test_alignment_is_required_and_header_is_verified(self):
        self.alignment.write_text('5 999\na AAA\n')
        with self.assertRaisesRegex(TIME.DatingError, 'dimensions'):
            self.prepare()
        self.alignment.unlink()
        with self.assertRaisesRegex(TIME.DatingError, 'alignment missing'):
            self.prepare()
        prepared = TIME.prepare_event(self.event, self.work, self.tx, self.timeline, numsites=250)
        self.assertEqual(prepared['sites'], 250)
        self.assertEqual(prepared['site_source'], 'explicit_numsites_override')

    def test_as_donor_dates_recipient_branch_rather_than_query_branch(self):
        self.qid.write_text(self.qid.read_text() + 'n__2@@101\tD1@@101\tD1\tproteins.fa\n')
        (self.work / 'filesdir/n__2@@101.phy.txt').write_text(self.alignment.read_text())
        prepared = self.prepare(dict(self.event, GeneName='D1@@101', Role='asDonor'))
        self.assertEqual(prepared['annotated'][0][id(prepared['branch'][0])], {'q@@201', 'R@@202'})

    def test_alignment_ids_map_query_and_database_names_and_taxid_delimiters(self):
        (self.work / 'Database_sequences_id.txt').write_text('n_42@@101\tD1@@101\n')
        self.alignment.write_text(self.alignment.read_text().replace('n__1@@201', 'n__1--201')
                                  .replace('D1@@101', 'n_42--101'))
        self.assertEqual(self.prepare()['sites'], 12)

    def test_id_maps_are_cached_and_invalidated_after_file_change(self):
        TIME._alignment_id_maps.cache_clear()
        self.prepare()
        self.prepare()
        self.assertEqual(TIME._alignment_id_maps.cache_info().misses, 1)
        self.assertEqual(TIME._alignment_id_maps.cache_info().hits, 1)
        self.qid.write_text('n__1@@201\twrong@@201\twrong\tproteins.fa\n')
        with self.assertRaisesRegex(TIME.DatingError, 'alignment missing'):
            self.prepare()
        self.assertEqual(TIME._alignment_id_maps.cache_info().misses, 2)

    def test_alignment_rejects_wrong_or_duplicate_ids_even_with_same_dimensions(self):
        original = self.alignment.read_text()
        for old, replacement in [('D1@@101', 'wrong@@101'), ('D1@@101', 'D2@@102')]:
            with self.subTest(replacement=replacement):
                self.alignment.write_text(original.replace(old, replacement))
                with self.assertRaisesRegex(TIME.DatingError, 'tip identities'):
                    self.prepare()

    def collated_fasta(self):
        return ''.join('>%s\nAAAAAA\nAAAAAA\n' % name
                       for name in ('Out@@401', 'D1@@101', 'D2@@102', 'q@@201', 'R@@202'))

    def test_collated_fasta_alignment_uses_real_length_and_names(self):
        self.alignment.unlink()
        directory = self.work / 'alignmentdir'
        directory.mkdir()
        fasta = directory / 'q.fas'
        fasta.write_text(self.collated_fasta())
        prepared = self.prepare()
        self.assertEqual(prepared['sites'], 12)
        self.assertEqual(prepared['alignment'], str(fasta.resolve()))
        fasta.write_text(self.collated_fasta().replace('>D1@@101', '>wrong@@101'))
        with self.assertRaisesRegex(TIME.DatingError, 'tip identities'):
            self.prepare()

    def test_collated_archive_in_finalpath_is_read_without_extraction(self):
        self.alignment.unlink()
        final = self.base / 'final output'
        final.mkdir()
        archive = final / 'alignmentdir.tar.gz'
        payload = self.collated_fasta().encode()
        with tarfile.open(archive, 'w:gz') as tar:
            member = tarfile.TarInfo('./alignmentdir/q.fas')
            member.size = len(payload)
            tar.addfile(member, io.BytesIO(payload))
        TIME._alignment_archive_index.cache_clear()
        prepared = TIME.prepare_event(self.event, self.work, self.tx, self.timeline, finalpath=final)
        TIME.prepare_event(self.event, self.work, self.tx, self.timeline, finalpath=final)
        self.assertEqual(prepared['sites'], 12)
        self.assertEqual(prepared['alignment'], str(archive.resolve()) + '::./alignmentdir/q.fas')
        self.assertEqual(prepared['site_source'], 'observed_alignment_archive')
        self.assertFalse((final / 'alignmentdir').exists())
        self.assertEqual(TIME._alignment_archive_index.cache_info().misses, 1)
        self.assertEqual(TIME._alignment_archive_index.cache_info().hits, 1)

    def test_ambiguous_collated_archive_is_rejected(self):
        self.alignment.unlink()
        payload = self.collated_fasta().encode()
        with tarfile.open(self.work / 'alignmentdir.tar.gz', 'w:gz') as tar:
            for _ in range(2):
                member = tarfile.TarInfo('alignmentdir/q.fas')
                member.size = len(payload)
                tar.addfile(member, io.BytesIO(payload))
        with self.assertRaisesRegex(TIME.DatingError, 'ambiguous'):
            self.prepare()

    def test_mixed_clade_is_not_a_calibration_even_when_timeline_has_its_lca(self):
        self.timeline['2'] = {'taxid':'2', 'age_mya':200, 'name':'Both', 'rank':'kingdom', 'source_tag':''}
        prepared = self.prepare()
        rejected = [row for row in prepared['rejected'] if row['taxid']=='2']
        self.assertEqual(rejected[0]['reason'], 'mixed donor and recipient clade')
        self.assertNotIn('2', {row['taxid'] for row in prepared['accepted']})

    def test_duplicate_species_copies_do_not_create_a_crown_anchor(self):
        self.rooted.write_text(TREE.replace('D2@@102','Dcopy@@101'))
        self.alignment.write_text(self.alignment.read_text().replace('D2@@102', 'Dcopy@@101'))
        # The donor species age must not be used as a duplicate-gene divergence.
        self.timeline['101'] = {'taxid':'101', 'age_mya':50, 'name':'D1', 'rank':'species', 'source_tag':''}
        prepared = self.prepare()
        self.assertTrue(any('multiple homolog' in row['reason'] for row in prepared['rejected']))
        self.assertEqual({row['taxid'] for row in prepared['accepted']}, {'20'})

    def test_partial_taxonomic_clade_is_not_monophyletic(self):
        self.tx.parent['103']='10'; self.tx.rank['103']='species'
        root, _ = TIME.parse_newick('(D3@@103:1,((D1@@101:1,D2@@102:1):1,(q@@201:1,R@@202:1):1):1);')
        ann = TIME.annotate_taxa(root, self.tx)
        _, donor, recipient = TIME.recipient_branch(root, self.event, self.tx, ann)
        accepted, rejected = TIME.calibration_candidates(root, self.tx, self.timeline, ann, donor, recipient)
        self.assertEqual({row['taxid'] for row in accepted}, {'20'})
        self.assertTrue(any('not monophyletic' in row['reason'] for row in rejected))

    def test_incompatible_taxonomic_subclades_are_rejected(self):
        self.tx.parent.update({'11':'10','12':'10','101':'11','102':'12','103':'11','104':'12'})
        self.tx.rank.update({'103':'species','104':'species'})
        root, _ = TIME.parse_newick('(((D1@@101:1,D2@@102:1):1,(D3@@103:1,D4@@104:1):1):1,(q@@201:1,R@@202:1):1);')
        ann = TIME.annotate_taxa(root, self.tx)
        _, donor, recipient = TIME.recipient_branch(root, self.event, self.tx, ann)
        accepted, rejected = TIME.calibration_candidates(root, self.tx, self.timeline, ann, donor, recipient)
        self.assertNotIn('10', {row['taxid'] for row in accepted})
        self.assertTrue(any('conflicts' in row['reason'] for row in rejected))

    def test_no_substitution_of_an_ancestor_age_for_a_younger_clade(self):
        self.tx.parent.update({'11':'10','101':'11','102':'11'})
        prepared = self.prepare()
        self.assertEqual({row['taxid'] for row in prepared['accepted']}, {'20'})

    def test_inconsistent_nested_calibrations_are_both_excluded(self):
        self.tx.parent.update({'11':'10', '101':'11', '102':'11', '103':'10'})
        self.tx.rank['103'] = 'species'
        self.timeline['11'] = {'taxid':'11', 'age_mya':110, 'name':'OlderChild', 'rank':'genus', 'source_tag':''}
        root, _ = TIME.parse_newick('((((D1@@101:1,D2@@102:1):1,D3@@103:1):1,(q@@201:1,R@@202:1):1):1,Out@@401:1);')
        ann = TIME.annotate_taxa(root, self.tx)
        _, donor, recipient = TIME.recipient_branch(root, self.event, self.tx, ann)
        accepted, rejected = TIME.calibration_candidates(root, self.tx, self.timeline, ann, donor, recipient)
        self.assertEqual({row['taxid'] for row in accepted}, {'20'})
        self.assertEqual({row['taxid'] for row in rejected if 'ancestor calibration' in row['reason']}, {'10','11'})

    def test_no_calibration_writes_a_reason_without_running_treepl(self):
        self.timeline.clear()
        prepared = self.prepare()
        with patch.object(TIME.subprocess, 'run', side_effect=AssertionError('should not run')), \
             self.assertRaisesRegex(TIME.DatingError, 'no compatible'):
            TIME.date_event(prepared, self.work, None, 100, 60, self.timeline_path)
        audit = json.loads(next((self.work / 'timeHGT').glob('*/evidence.json')).read_text())
        self.assertEqual(audit['status'], 'skipped')

    def test_conflicting_timeline_audit_preserves_rows_and_other_calibrations(self):
        self.timeline_path.write_text('genus\tA\t10\t10\ngenus\tA\t10\t20\ngenus\tB\t20\t80\n')
        TIME.write_table(self.work / 'HGT_final_info.txt', list(self.event), [self.event, dict(self.event, GeneName='D1@@101')])
        # A missing alignment exercises the CLI audit without launching treePL.
        self.alignment.unlink()
        result = subprocess.run([sys.executable, str(ROOT / 'blocks/timeHGT'),
                                 '-dbpath', str(self.db), '-pp', str(self.work)],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        skipped = TIME.parse_hgt_info(self.work / 'HGT_time_skipped.tsv')
        self.assertEqual(len(skipped), 2)
        self.assertIn('alignment missing', skipped[0]['Reason'])
        audit = json.loads((self.work / 'HGT_timeline_audit.json').read_text())
        self.assertEqual(audit['accepted_records'], 1)
        self.assertEqual([row['canonical_taxid'] for row in audit['rejected_records']], ['10', '10'])
        self.assertEqual([row['age_mya'] for row in audit['rejected_records']], [10, 20])
        self.assertEqual([row['raw_line'] for row in audit['rejected_records']],
                         ['genus\tA\t10\t10', 'genus\tA\t10\t20'])

    def test_clock_validation_does_not_hide_nonultrametric_output(self):
        tree, _ = TIME.parse_newick('(a:100,b:50);')
        with self.assertRaisesRegex(TIME.DatingError, 'not ultrametric'):
            TIME.node_ages(tree)

    def dated_text(self, prepared):
        labels = prepared['labels']
        return '(%s:200,((%s:100,%s:100):50,(%s:80,%s:80):70):50);' % tuple(
            labels[name] for name in ['Out@@401','D1@@101','D2@@102','q@@201','R@@202'])

    def test_interval_extraction_audit_config_and_column_writeback(self):
        prepared = self.prepare()
        def fitted(command, cwd, **kwargs):
            folder = Path(cwd)
            cfg = (folder / 'treepl.cfg').read_text()
            self.assertIn('numsites = 12\n', cfg)
            self.assertIn('\nthorough\n', cfg)
            self.assertNotIn('mrca = hgt', cfg)
            self.assertNotIn('[thorough]', cfg)
            (folder / 'dated.tre').write_text(self.dated_text(prepared))
            return subprocess.CompletedProcess(command, 0)
        with patch.object(TIME.subprocess, 'run', side_effect=fitted):
            result = TIME.date_event(prepared, self.work, '/bin/true', 100, 60, self.timeline_path)
        self.assertEqual(result['HGTtime(Mya)'], '80-150')
        self.assertEqual(result['DatingStatus'], 'dated_conditional')
        evidence = json.loads((self.work / result['EvidencePath']).read_text())
        self.assertEqual(evidence['recipient_tips'], ['R@@202','q@@201'])
        final = self.work / 'HGT_final_info.txt'
        TIME.write_table(final, list(self.event), [self.event])
        TIME._fill_timehgt_column(final, [result])
        self.assertEqual(TIME.parse_hgt_info(final)[0]['timeHGT'], '80-150')

    def test_stale_dated_output_cannot_masquerade_as_success(self):
        prepared = self.prepare()
        def failed(command, cwd, **kwargs):
            return subprocess.CompletedProcess(command, 1)
        with patch.object(TIME.subprocess, 'run', side_effect=failed), self.assertRaisesRegex(TIME.DatingError, 'treePL failed'):
            TIME.date_event(prepared, self.work, '/bin/false', 100, 60, self.timeline_path)

    def test_fixed_calibration_violation_is_rejected(self):
        prepared = self.prepare()
        def bad(command, cwd, **kwargs):
            (Path(cwd) / 'dated.tre').write_text(self.dated_text(prepared).replace(':80', ':79').replace(':70', ':71'))
            return subprocess.CompletedProcess(command, 0)
        with patch.object(TIME.subprocess, 'run', side_effect=bad), self.assertRaisesRegex(TIME.DatingError, 'violates fixed'):
            TIME.date_event(prepared, self.work, '/bin/true', 100, 60, self.timeline_path)

    def test_infer_geological_bounds_donor_and_recipient_coexistence(self):
        # Kingdom 2 has age 250; Donor genus 10 has crown 60 (so donor stem = 250);
        # Recipient genus 20 has crown 80, stem 250.
        self.timeline['2'] = {'taxid': '2', 'age_mya': 250.0, 'name': 'RootClade', 'rank': 'kingdom', 'source_tag': ''}
        self.timeline['10']['age_mya'] = 60.0
        # 1) Single-species recipient (201, rank=species) without RootedTree -> [0, min(T_stem(201)=80, T_stem(10)=250)] = 0-80 Mya
        ev_single = {
            'GeneName': 'q@@201', 'Shortname': 'q', 'Role': 'asReceptor',
            'DonorTaxid': '10', 'ReceptorTaxid': '201', 'RootedTree': 'NA',
            'MSMH_OUT': 'D1@@101', 'MSMH_IN': 'q@@201',
        }
        res_s = TIME.infer_geological_bounds(ev_single, self.tx, self.timeline, sampled_host_taxids={'201', '202'})
        self.assertEqual(res_s['HGTtime(Mya)'], '0-80')
        self.assertEqual(res_s['DatingStatus'], 'inferred_coexistence_bounded')

        # 2) Young donor stem tightens recipient upper bound:
        # Add donor subgenus 15 under 10 (crown 60 -> donor stem = 60 Mya!), single recipient species 201 (stem 80 Mya) -> tightened to 0-60 Mya!
        self.tx.parent['15'] = '10'
        self.tx.rank['15'] = 'subgenus'
        self.timeline['15'] = {'taxid': '15', 'age_mya': 25.0, 'name': 'YoungDonor', 'rank': 'subgenus', 'source_tag': ''}
        ev_young_donor = dict(ev_single, DonorTaxid='15')
        res_yd = TIME.infer_geological_bounds(ev_young_donor, self.tx, self.timeline, sampled_host_taxids={'201', '202'})
        self.assertEqual(res_yd['HGTtime(Mya)'], '0-60')
        self.assertIn('donor_stem', res_yd['IntervalMeaning'])

        # 3) Multi-species recipient clade 20 (crown 80, stem 250) with donor 10 (stem 250) -> 80-250 Mya
        ev_clade = dict(ev_single, ReceptorTaxid='20', MSMH_IN='q@@201,R@@202')
        res_c = TIME.infer_geological_bounds(ev_clade, self.tx, self.timeline, sampled_host_taxids={'201', '202'})
        self.assertEqual(res_c['HGTtime(Mya)'], '80-250')

    def test_cli_infer_geological_bounds_populates_undated_events(self):
        ev_undated = dict(self.event, RootedTree='NA', ReceptorTaxid='201')
        TIME.write_table(self.work / 'HGT_final_info.txt', list(ev_undated), [ev_undated])
        res = subprocess.run(
            [sys.executable, str(ROOT / 'blocks/timeHGT'),
             '-dbpath', str(self.db), '-pp', str(self.work),
             '--infer-geological-bounds', '--fill-inferred-timehgt'],
            capture_output=True, text=True,
        )
        self.assertEqual(res.returncode, 0, res.stderr)
        rows_out = TIME.parse_hgt_info(self.work / 'HGT_final_info.txt')
        self.assertEqual(rows_out[0]['timeHGT'], 'no_treePL:0-80')
        self.assertEqual(rows_out[0]['TreePLStatus'], 'no_treePL_inferred_geological_bounds')
        self.assertEqual(rows_out[0]['InferredTimeHGT'], '0-80')
        self.assertEqual(rows_out[0]['InferredMidpointMya'], '40')
        self.assertTrue(rows_out[0]['TimeInferenceBasis'].startswith('no_treePL:'))


if __name__ == '__main__':
    unittest.main()
