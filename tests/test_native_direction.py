"""Native integration regressions: compile C and exercise the real output path."""
import csv
import io
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from test_hgt_direction import ROOT, load_block, taxonomy, write_taxonomy
from lib.hgt_direction import assess_info_file, append_direction_columns

TREE = '(Out--o2@@401:1,(Donor--a3@@103:1,(Donor--a1@@101:1,(Donor--a2@@102:1,(Host--q@@201:1,Host--b@@202:1)95:1)95:1)95:1)95:1);'


class NativeIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('cc'):
            raise unittest.SkipTest('C compiler unavailable')
        cls.build = tempfile.TemporaryDirectory()
        cls.binary = Path(cls.build.name) / 'nestedin13c'
        src = ROOT / 'blocks/nestedin13c_src'
        subprocess.run(['cc', '-O1', '-std=gnu11', '-D_GNU_SOURCE', '-o', str(cls.binary),
                        *[str(src / f) for f in ('main.c', 'hgt.c', 'newick.c', 'phylo.c', 'taxonomy.c', 'util.c')],
                        '-lm', '-lpthread'], check=True, capture_output=True)
        cls.block = load_block('inferHGT')

    @classmethod
    def tearDownClass(cls):
        cls.build.cleanup()

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.work = self.base / 'smoke_dir'
        (self.work / 'treedir').mkdir(parents=True)
        self.tree = self.work / 'treedir/Host--q@@201.treefile'
        self.tree.write_text(TREE + '\n')
        self.qid = self.work / 'Query_sequences_id.txt'
        self.qid.write_text('n__1@@201\tHost--q@@201\tquery\tproteins.faa\n')
        (self.work / 'Database_sequences_id.txt').write_text('')
        self.db = self.base / 'db'
        write_taxonomy(self.db, taxonomy())
        self.rdb = self.db / 'routinedatabase'
        (self.rdb / 'taxonomy').symlink_to(self.rdb / 'taxdump')
        self.og = self.base / 'outgroup.txt'
        self.og.write_text('Out--o2@@401\n')
        self.info = self.work / 'HGT_smoke.info.txt'

    def run_native(self, extra=()):
        for p in self.work.glob('HGT_smoke.info.txt*'):
            p.unlink()
        r = subprocess.run([str(self.binary), '-dbpath', str(self.rdb), '-dir', str(self.work / 'treedir'),
                            '-don', 'Donor', '-opt', 'Host', '-ign', 'Out', '-cut', '70',
                            '-ssn', '1', '-asn', '1', '-ogs', '0', '-mrn', '0', '-mdn', '0',
                            '--root-method', 'outgroup', '--root-outgroup', str(self.og), *extra],
                           capture_output=True, text=True)
        return r

    def test_native_output_stem_preserves_species_underscores(self):
        for directory, stem in [('E_coli', 'E_coli'), ('E_coli_dir', 'E_coli'),
                                ('plain', 'plain'), ('E_coli_middle', 'E_coli')]:
            with self.subTest(directory=directory):
                work = self.base / 'parent_with_underscores' / directory
                trees = work / 'treedir'
                trees.mkdir(parents=True)
                (trees / self.tree.name).write_text(TREE + '\n')
                command = [str(self.binary), '-dbpath', str(self.rdb), '-dir', str(trees),
                           '-don', 'Donor', '-opt', 'Host', '-ign', 'Out', '-cut', '70',
                           '-ssn', '1', '-asn', '1', '-ogs', '0', '-mrn', '0', '-mdn', '0',
                           '--root-method', 'outgroup', '--root-outgroup', str(self.og)]
                result = subprocess.run(command, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                info = work / ('HGT_' + stem + '.info.txt')
                self.assertTrue(info.is_file())
                self.assertTrue(Path(str(info) + '.native.tsv').is_file())
                self.assertEqual(self.block.hgt_stem(str(work)), stem)
                self.assertGreater(len(info.read_text().splitlines()), 1)

    def test_native_to_final_without_python_tree_reassessment(self):
        self.prepare_observed_metrics()
        self.assertEqual(self.run_native().returncode, 0)
        with patch('lib.hgt_direction.Taxonomy.load', side_effect=AssertionError('duplicated taxonomy load')):
            self.block._build_hgt_info_from_nestedin13(str(self.work), str(self.work), str(self.db))
        self.block.run_hgt_filter(str(self.work), str(self.work), dbpath=str(self.db), nofilter=True, singleseq=True)
        final = self.work / 'HGT_final_info.txt'
        with final.open() as f:
            reader = csv.DictReader(f, delimiter='\t'); rows = list(reader); header = reader.fieldnames
        self.assertEqual(header[2:5], ['Role', 'DirectionScore', 'DirectionPvalue'])
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]['Role'], 'asReceptor')
        self.assertEqual(rows[0]['NodeLevel'], '1')
        self.assertEqual(float(rows[0]['DirectionScore']), 1)
        self.assertEqual(rows[0]['DirectionPvalue'], 'NA')
        self.assertEqual(rows[0]['DirectionStatus'], 'conditional')
        self.assertEqual(rows[0]['InformativeRoots'], '1')
        evidence = json.loads((self.work / rows[0]['DirectionEvidence']).read_text())
        self.assertIn('RootVoteDetails', evidence)
        self.assertTrue((self.work / rows[0]['RootAlternatives']).is_file())
        before = final.read_text(); append_direction_columns(final, self.work)
        self.assertEqual(before, final.read_text())

    def test_no_timeline_and_reversed_ages_do_not_change_direction(self):
        self.assertEqual(self.run_native().returncode, 0)
        first = list(csv.reader(io.StringIO(self.info.read_text()), delimiter='\t'))[1]
        (self.rdb / 'TimeLine.txt').unlink()
        self.assertEqual(self.run_native().returncode, 0)
        second = list(csv.reader(io.StringIO(self.info.read_text()), delimiter='\t'))[1]
        self.assertEqual(first[1], second[1]); self.assertEqual(second[3], 'NA'); self.assertEqual(second[5], 'NA')

    def test_merged_query_taxid(self):
        self.tree.unlink(); self.tree = self.work / 'treedir/Host--q@@999.treefile'
        self.tree.write_text(TREE.replace('q@@201', 'q@@999') + '\n')
        self.assertEqual(self.run_native().returncode, 0)
        row = self.info.read_text().splitlines()[1].split('\t')
        self.assertEqual(row[1], 'asReceptor')

    def test_strong_node_threshold_and_invalid_tree(self):
        self.assertEqual(self.run_native(('-ssn','99')).returncode, 0)
        self.assertEqual(len(self.info.read_text().splitlines()), 1)
        self.tree.write_text('(broken:1,')
        self.assertEqual(self.run_native().returncode, 1)

    def test_unknown_outgroup_never_silently_falls_back_to_confident_role(self):
        self.og.write_text('absent@@401\n')
        self.assertEqual(self.run_native().returncode, 0)
        for row in list(csv.reader(io.StringIO(self.info.read_text()), delimiter='\t'))[1:]:
            self.assertEqual(row[1], 'unresolved')

    def test_incomplete_native_sidecar_is_not_overwritten_by_legacy_analysis(self):
        self.run_native()
        sidecar = Path(str(self.info) + '.native.tsv')
        sidecar.write_text(sidecar.read_text().splitlines()[0] + '\n')
        with self.assertRaisesRegex(ValueError, 'does not cover'):
            assess_info_file(self.info, self.work, self.work, self.db)

    def test_fractional_support_and_quoted_comma_leaf(self):
        self.run_native(); expected = self.info.read_text()
        self.run_native(('-cut', '.7'))
        self.assertEqual(expected, self.info.read_text())
        self.tree.write_text(TREE.replace('Donor--a1@@101', "'Donor--a1, strain@@101'") + '\n')
        self.assertEqual(self.run_native().returncode, 0)
        self.assertEqual(self.info.read_text().splitlines()[1].split('\t')[1], 'asReceptor')

    def prepare_observed_metrics(self):
        # The host reference is outside the candidate clade. Its measured score
        # and distance, not a default missing-hit value, supply the comparison.
        td = self.rdb / 'taxdump'
        nodes = (td / 'nodes.dmp').read_text().replace('10\t|\t3', '10\t|\t1000').replace('20\t|\t3', '20\t|\t2000')
        nodes += '1000\t|\t2\t|\tfamily\t|\n2000\t|\t2\t|\tfamily\t|\n21\t|\t2000\t|\tgenus\t|\n203\t|\t21\t|\tspecies\t|\n'
        (td / 'nodes.dmp').write_text(nodes)
        text = '(Out--o2@@401:1,(Host--reference@@203:1,(Donor--a3@@103:1,(Donor--a1@@101:1,(Donor--a2@@102:1,(n__1@@201:1,Host--b@@202:1)95:1)95:1)95:1)95:1)95:1);'
        self.tree.unlink();self.tree=self.work/'treedir/n__1@@201.treefile';self.tree.write_text(text+'\n')
        mappings = [('n__2@@101','Donor--a1@@101'),('n__3@@102','Donor--a2@@102'),('n__4@@103','Donor--a3@@103'),('n__5@@203','Host--reference@@203'),('n__6@@202','Host--b@@202')]
        (self.work/'Database_sequences_id.txt').write_text(''.join(a+'\t'+n+'\n' for a,n in mappings))
        files=self.work/'filesdir';files.mkdir()
        blast=''
        for nid, score, ev in [('n__2@@101',100,'1e-50'),('n__3@@102',90,'1e-45'),('n__4@@103',80,'1e-40'),('n__5@@203',30,'1e-5'),('n__6@@202',60,'1e-10')]:
            blast += '>'+nid+'\n Score = '+str(score)+' bits (100), Expect = '+ev+'\n'
        (files/'n__1@@201_2refseq').write_text(blast)

    def test_merged_evidence_is_authoritative_when_legacy_hits_coexist(self):
        self.prepare_observed_metrics()
        legacy = self.work / 'filesdir/n__1@@201_2refseq'
        merged = legacy.with_name(legacy.name + '_merged')
        legacy.rename(merged)
        for coexist in (False, True):
            with self.subTest(legacy=coexist):
                if coexist:
                    legacy.write_text(merged.read_text().replace('1e-50', '1e-180'))
                result = self.run_native()
                self.assertEqual(result.returncode, 0, result.stderr)
                row = self.info.read_text().splitlines()[1].split('\t')
                self.assertEqual(row[8:10], ['45.0(100.0)', '70.0(100.0)'])

    def test_alias_query_and_observed_metrics(self):
        self.prepare_observed_metrics()
        r=self.run_native();self.assertEqual(r.returncode,0,r.stderr)
        row=list(csv.reader(io.StringIO(self.info.read_text()),delimiter='\t'))[1]
        self.assertEqual(row[0],'Host--q@@201')
        self.assertEqual(row[8],'45.0(100.0)')
        self.assertEqual(row[9],'70.0(100.0)')
        self.assertEqual(row[10],'33.33(100.0)')

    def test_conflicting_candidate_directions_stay_unresolved_on_repeated_join(self):
        self.prepare_observed_metrics()
        self.run_native()
        native=Path(str(self.info)+'.native.tsv')
        data=list(csv.reader(io.StringIO(native.read_text()),delimiter='\t'))
        duplicate=list(data[1]);duplicate[1]='asDonor';duplicate[11]='20'
        fields={name:i for i,name in enumerate(data[0])}
        for name,value in [('ReceptorVotes','0'),('DonorVotes','1'),('DirectionPreference','asDonor')]:
            duplicate[fields[name]]=value
        data.append(duplicate)
        native.write_text('\n'.join('\t'.join(r) for r in data)+'\n')
        with self.info.open('a') as f:f.write('\t'.join(duplicate[:12])+'\n')
        self.block._build_hgt_info_from_nestedin13(str(self.work),str(self.work),str(self.db))
        self.block.run_hgt_filter(str(self.work),str(self.work),dbpath=str(self.db),nofilter=True,singleseq=True)
        final=self.work/'HGT_final_info.txt';before=final.read_text()
        row=list(csv.DictReader(io.StringIO(before),delimiter='\t'))[0]
        self.assertEqual(row['Role'],'unresolved');self.assertEqual(row['DirectionScore'],'NA')
        self.assertEqual(row['DirectionReason'],'conflicting_candidate_directions')
        append_direction_columns(final,self.work);self.assertEqual(final.read_text(),before)

    def test_native_summary_consumer_uses_column_names(self):
        self.prepare_observed_metrics()
        self.run_native(); self.block._build_hgt_info_from_nestedin13(str(self.work), str(self.work), str(self.db))
        self.block.run_hgt_filter(str(self.work), str(self.work), dbpath=str(self.db), nofilter=True, singleseq=True)
        final = self.work / 'HGT_final_info.txt'
        rows = list(csv.reader(io.StringIO(final.read_text()), delimiter='\t'))
        rows[1][rows[0].index('SuperFamilyTerm')] = 'SF123'
        rows[1][rows[0].index('OG1157Term')] = 'OG456'
        final.write_text('\n'.join('\t'.join(r) for r in rows)+'\n')
        across = load_block('acrossgenomes')
        self.assertEqual(across.read_hgtinfo(str(final))['query'], ('SF123', 'Taxon_10', 'OG456'))

if __name__ == '__main__':
    unittest.main()
