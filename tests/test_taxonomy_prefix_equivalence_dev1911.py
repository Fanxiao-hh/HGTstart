import csv
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / 'lib') not in sys.path:
    sys.path.insert(0, str(ROOT / 'lib'))

import caller_steps as cs  # noqa: E402
import donor_policy  # noqa: E402
import ex_global_families as egf  # noqa: E402
from metabolic_pathway_plotter import render_metabolic_pathways, select_featured_pathways  # noqa: E402
import reference_comparison as rc  # noqa: E402
import taxonomy_canonical as tc  # noqa: E402
from vendor_tools import find_tool  # noqa: E402


def _write_mini_taxdump(db_dir: Path) -> Path:
    tax = db_dir / 'routinedatabase/taxdump'
    tax.mkdir(parents=True, exist_ok=True)
    nodes = [
        ('1', '1', 'no rank', 'root'),
        ('131567', '1', 'no rank', 'cellular organisms'),
        ('2', '131567', 'superkingdom', 'Bacteria'),
        ('1224', '2', 'phylum', 'Pseudomonadota'),
        ('562', '1224', 'species', 'Escherichia coli'),
        ('2157', '131567', 'superkingdom', 'Archaea'),
        ('28890', '2157', 'kingdom', 'Methanobacteriati'),
        ('2236', '28890', 'phylum', 'Methanobacteriota'),
        ('224325', '2236', 'species', 'Archaeoglobus fulgidus'),
        ('2759', '131567', 'superkingdom', 'Eukaryota'),
        ('33090', '2759', 'kingdom', 'Viridiplantae'),
        ('35493', '33090', 'phylum', 'Streptophyta'),
        ('3702', '35493', 'species', 'Arabidopsis thaliana'),
        ('3041', '33090', 'phylum', 'Chlorophyta'),
        ('3055', '3041', 'species', 'Chlamydomonas reinhardtii'),
        ('2763', '2759', 'phylum', 'Rhodophyta'),
        ('2769', '2763', 'species', 'Chondrus crispus'),
        ('38254', '2759', 'class', 'Glaucocystophyceae'),
        ('2762', '38254', 'species', 'Cyanophora paradoxa'),
        ('33634', '2759', 'clade', 'Stramenopiles'),
        ('2880', '33634', 'species', 'Ectocarpus siliculosus'),
        ('33630', '2759', 'clade', 'Alveolata'),
        ('5833', '33630', 'species', 'Plasmodium falciparum'),
        ('554915', '2759', 'clade', 'Amoebozoa'),
        ('44689', '554915', 'species', 'Dictyostelium discoideum'),
        ('2611352', '2759', 'clade', 'Discoba'),
        ('5691', '2611352', 'species', 'Trypanosoma brucei'),
        ('4751', '2759', 'kingdom', 'Fungi'),
        ('4932', '4751', 'species', 'Saccharomyces cerevisiae'),
        ('33208', '2759', 'kingdom', 'Metazoa'),
        ('9606', '33208', 'species', 'Homo sapiens'),
        ('10239', '1', 'superkingdom', 'Viruses'),
    ]
    with (tax / 'nodes.dmp').open('w') as nf, (tax / 'names.dmp').open('w') as nmf:
        for tid, pid, rnk, sci in nodes:
            nf.write(f'{tid}\t|\t{pid}\t|\t{rnk}\t|\n')
            nmf.write(f'{tid}\t|\t{sci}\t|\t\t|\tscientific name\t|\n')
    (tax / 'merged.dmp').write_text('')
    (db_dir / 'routinedatabase/TimeLine.txt').write_text(
        'x\tx\t2\t3936\nx\tx\t33090\t1160\nx\tx\t35493\t850\nx\tx\t33634\t900\nx\tx\t33630\t950\n'
    )
    tax_link = db_dir / 'routinedatabase/taxonomy'
    if not tax_link.exists():
        tax_link.symlink_to(tax)
    return tax


class TaxonomyPrefixEquivalenceDev1911Tests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.db = self.base / 'db'
        self.taxdir = _write_mini_taxdump(self.db)
        self.binary = Path(find_tool('nestedin13c'))

    def test_1_canonical_equivalence_table_and_lineage_3term(self):
        parent, rank, names = cs.load_taxonomy(str(self.taxdir))
        # Archaea new NCBI kingdom Methanobacteriati -> Archaea--
        self.assertTrue(cs.lineage_3term('224325', parent, rank, names).startswith('Archaea--Methanobacteriota--'))
        # Cyanophora paradoxa (2762 under Glaucocystophyceae 38254) -> Glaucophyta--Glaucophyta--
        self.assertTrue(cs.lineage_3term('2762', parent, rank, names).startswith('Glaucophyta--Glaucophyta--'))

        # Canonical clade mapping across subdb / exclude/subdb / query forms
        self.assertEqual(tc.canonical_clade('Archaeplastida.Viridiplantae', 'Streptophyta'), 'Viridiplantae')
        self.assertEqual(tc.canonical_clade('Viridiplantae', 'Tracheophyta'), 'Viridiplantae')
        self.assertEqual(tc.canonical_clade('Archaeplastida.Rhodophyta', 'Rhodophyta'), 'Rhodophyta')
        self.assertEqual(tc.canonical_clade('Archaeplastida', 'Glaucophyta'), 'Glaucophyta')
        self.assertEqual(tc.canonical_clade('Eukaryota', 'NA', taxid='2762', parent_map=parent), 'Glaucophyta')
        self.assertEqual(tc.canonical_clade('Methanobacteriati', 'Methanobacteriota'), 'Archaea')
        self.assertEqual(tc.canonical_clade('Bacillati', 'Bacillota'), 'Bacteria')
        self.assertEqual(tc.canonical_clade('NA', 'Discosea'), 'Amoebozoa')
        self.assertEqual(tc.canonical_clade('NA', 'Euglenozoa'), 'Excavata')
        self.assertEqual(tc.canonical_clade('Heunggongvirae', 'Uroviricota'), 'Viruses')
        self.assertEqual(tc.canonical_clade('Opisthokonta.Choanoflagellata', 'NA'), 'Choanoflagellata')
        self.assertEqual(tc.canonical_clade('Chromalveolate', 'Stramenopiles'), 'Stramenopiles')

        # Self-skip policy
        self.assertTrue(tc.should_skip_donor('Archaeplastida', 'Viridiplantae'))
        self.assertTrue(tc.should_skip_donor('Viridiplantae', 'Viridiplantae'))
        self.assertFalse(tc.should_skip_donor('Rhodophyta', 'Viridiplantae'))
        self.assertTrue(tc.should_skip_donor('Chromalveolate', 'Stramenopiles'))
        self.assertTrue(tc.should_skip_donor('Stramenopiles', 'Stramenopiles'))
        self.assertFalse(tc.should_skip_donor('Alveolata', 'Stramenopiles'))
        self.assertTrue(tc.should_skip_donor('Archaea', 'Methanobacteriati'))

        # Strict MSMH_OUT source_class (never MSMH_IN)
        row_euk_na = {
            'Shortname': 'g1',
            'MSMH_OUT': 'NA--Discosea--Acanthamoeba.XP_1@@554915',
            'MSMH_IN': 'Bacteria--Pseudomonadota--Fake.WP_1@@562',
        }
        self.assertEqual(rc.source_class(row_euk_na), 'eukhgt')
        self.assertEqual(rc.outside_names(row_euk_na), ['NA--Discosea--Acanthamoeba.XP_1@@554915'])

    def test_2_nestedin13c_eliminates_self_viridiplantae_and_restores_bacterial_hgt(self):
        work = self.base / 'arab_work'
        (work / 'treedir').mkdir(parents=True)
        (work / 'filesdir').mkdir(parents=True)

        q = 'Viridiplantae--Streptophyta--Arabith.NP_001190623.1@@3702'
        v_sub1 = 'Archaeplastida.Viridiplantae--Streptophyta--Oryza.XP_1@@35493'
        v_sub2 = 'Archaeplastida.Viridiplantae--Chlorophyta--Chlamy.XP_2@@3055'
        v_na = 'Viridiplantae--Streptophyta--Nymphaea.NACA1@@35493'
        b1 = 'Bacteria--Pseudomonadota--Escherichia.WP_1@@562'
        b2 = 'Bacteria--Pseudomonadota--Simkania.WP_2@@1224'
        b3 = 'Bacteria--Pseudomonadota--Chlamydia.WP_3@@2'

        # Tree where query + subdb green plants nest inside Bacteria
        nwk = (
            f'(({b3}:0.5,({b2}:0.3,({b1}:0.2,'
            f'({v_sub2}:0.18,({v_na}:0.12,({q}:0.08,{v_sub1}:0.09)95:0.1)92:0.12)94:0.15)96:0.2)95:0.25),'
            f'Archaea--Methanobacteriota--Af.WP_9@@224325:0.8,Metazoa--Chordata--Hs.NP_9@@9606:0.9);'
        )
        (work / 'treedir' / f'{q}.treefile').write_text(nwk + '\n')
        (work / 'Query_sequences_id.txt').write_text(f'n__1@@3702\t{q}\tNP_001190623.1\tf.faa\tg\tSINGLESEQ\tHOG:P1\tNA\tNA\tTARGET\n')
        db_entries = [
            ('n__10@@35493', v_sub1),
            ('n__11@@3055', v_sub2),
            ('n__12@@35493', v_na),
            ('n__20@@562', b1),
            ('n__21@@1224', b2),
            ('n__22@@2', b3),
            ('n__30@@224325', 'Archaea--Methanobacteriota--Af.WP_9@@224325'),
            ('n__31@@9606', 'Metazoa--Chordata--Hs.NP_9@@9606'),
        ]
        (work / 'Database_sequences_id.txt').write_text(''.join(f'{k}\t{v}\n' for k, v in db_entries))
        (work / 'filesdir/n__1@@3702_2refseq_merged').write_text(
            '>n__10@@35493\n Score = 320 bits (100), Expect = 1e-110\n'
            '>n__20@@562\n Score = 260 bits (100), Expect = 1e-85\n'
            '>n__21@@1224\n Score = 240 bits (100), Expect = 1e-78\n'
            '>n__31@@9606\n Score = 80 bits (100), Expect = 1e-15\n'
        )

        # 2a. Direct -don Archaeplastida -opt Viridiplantae MUST produce 0 self-plant candidates!
        r_arch = subprocess.run(
            [str(self.binary), '-dbpath', str(self.db / 'routinedatabase'),
             '-dir', str(work / 'treedir'), '-don', 'Archaeplastida', '-opt', 'Viridiplantae',
             '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '2', '-mrn', '0', '-mdn', '0'],
            capture_output=True, text=True,
        )
        self.assertEqual(r_arch.returncode, 0, r_arch.stderr)
        arch_dir = work / 'treedir.FromArchaeplastida_Cut70.0_WithViridiplantae_OutGrpSz2.trees'
        arch_trees = list(arch_dir.glob('*.tree*')) if arch_dir.is_dir() else []
        self.assertEqual(len(arch_trees), 0, f'Expected 0 self-Archaeplastida candidates, got {arch_trees}')

        # 2b. -don NA -opt Viridiplantae MUST NOT match "NACA1" in Nymphaea.NACA1!
        r_na = subprocess.run(
            [str(self.binary), '-dbpath', str(self.db / 'routinedatabase'),
             '-dir', str(work / 'treedir'), '-don', 'NA', '-opt', 'Viridiplantae',
             '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '2', '-mrn', '0', '-mdn', '0'],
            capture_output=True, text=True,
        )
        self.assertEqual(r_na.returncode, 0, r_na.stderr)
        na_dir = work / 'treedir.FromNA_Cut70.0_WithViridiplantae_OutGrpSz2.trees'
        na_trees = list(na_dir.glob('*.tree*')) if na_dir.is_dir() else []
        self.assertEqual(len(na_trees), 0)

        # 2c. -don Bacteria -opt Viridiplantae cleanly detects Bacterial HGT with Archaeplastida.Viridiplantae in MSMH_IN!
        r_bac = subprocess.run(
            [str(self.binary), '-dbpath', str(self.db / 'routinedatabase'),
             '-dir', str(work / 'treedir'), '-don', 'Bacteria', '-opt', 'Viridiplantae',
             '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '2', '-mrn', '0', '-mdn', '0'],
            capture_output=True, text=True,
        )
        self.assertEqual(r_bac.returncode, 0, r_bac.stderr)
        info_f = work / 'HGT_arab_work.info.txt'
        self.assertTrue(info_f.is_file())
        info_lines = [ln for ln in info_f.read_text().splitlines() if ln and not ln.startswith('#')]
        self.assertGreaterEqual(len(info_lines), 1)
        for ln in info_lines:
            cols = ln.split('\t')
            msmh_out, msmh_in = cols[6], cols[7]
            self.assertTrue(msmh_out.startswith('Bacteria--'), msmh_out)
            self.assertNotIn('Viridiplantae', msmh_out)
            self.assertIn('Archaeplastida.Viridiplantae--', msmh_in)

    def test_3_stramenopiles_and_archaea_legacy_trees_in_nestedin13c(self):
        # Stramenopiles query: Chromalveolate--Stramenopiles is self (MSMH_IN), Chromalveolate--Alveolata is donor (MSMH_OUT)
        work = self.base / 'stram_work'
        (work / 'treedir').mkdir(parents=True)
        (work / 'filesdir').mkdir(parents=True)
        q = 'Chromalveolate--Stramenopiles--Ectocarpus.Ec1@@2880'
        s_sib = 'Chromalveolate--Stramenopiles--Saccharina.Sj1@@33634'
        alv1 = 'Chromalveolate--Alveolata--Plasmodium.Pf1@@5833'
        alv2 = 'Chromalveolate--Alveolata--Toxoplasma.Tg1@@33630'
        nwk = (
            f'(({alv2}:0.3,({alv1}:0.2,({q}:0.08,{s_sib}:0.09)95:0.15)96:0.2)94:0.3,'
            f'Bacteria--Pseudomonadota--Ec.WP_1@@562:0.8,Metazoa--Chordata--Hs.NP_1@@9606:0.9,Fungi--Ascomycota--Sc.NP_2@@4932:0.85);'
        )
        (work / 'treedir' / f'{q}.treefile').write_text(nwk + '\n')
        (work / 'Query_sequences_id.txt').write_text(f'n__1@@2880\t{q}\tEc1\tf.faa\tg\tSINGLESEQ\tNA\tNA\tNA\tTARGET\n')
        (work / 'Database_sequences_id.txt').write_text(
            f'n__2@@33634\t{s_sib}\nn__3@@5833\t{alv1}\nn__4@@33630\t{alv2}\n'
            'n__5@@562\tBacteria--Pseudomonadota--Ec.WP_1@@562\n'
        )
        (work / 'filesdir/n__1@@2880_2refseq_merged').write_text(
            '>n__3@@5833\n Score = 220 bits (100), Expect = 1e-70\n'
            '>n__2@@33634\n Score = 250 bits (100), Expect = 1e-80\n'
            '>n__5@@562\n Score = 90 bits (100), Expect = 1e-18\n'
        )
        r_alv = subprocess.run(
            [str(self.binary), '-dbpath', str(self.db / 'routinedatabase'),
             '-dir', str(work / 'treedir'), '-don', 'Alveolata', '-opt', 'Stramenopiles',
             '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '2', '-mrn', '0', '-mdn', '0'],
            capture_output=True, text=True,
        )
        self.assertEqual(r_alv.returncode, 0, r_alv.stderr)
        s_info = work / 'HGT_stram_work.info.txt'
        self.assertTrue(s_info.is_file())
        s_lines = [ln for ln in s_info.read_text().splitlines() if ln and not ln.startswith('#')]
        self.assertGreaterEqual(len(s_lines), 1)
        for ln in s_lines:
            cols = ln.split('\t')
            self.assertIn('Chromalveolate--Alveolata--Plasmodium.Pf1@@5833', cols[6])
            self.assertNotIn('Stramenopiles', cols[6])
            self.assertIn('Chromalveolate--Stramenopiles--', cols[7])

        # Archaea legacy tree: Methanobacteriati query with Archaea-- homologs -> 0 self-Archaea candidates!
        awork = self.base / 'arch_work'
        (awork / 'treedir').mkdir(parents=True)
        (awork / 'filesdir').mkdir(parents=True)
        aq = 'Methanobacteriati--Methanobacteriota--Archaeoglobus.AF1@@224325'
        a1 = 'Archaea--Methanobacteriota--Methanococcus.MC1@@2236'
        a2 = 'Archaea--Thermoproteota--Sulfolobus.SS1@@2157'
        anwk = f'(({a2}:0.3,({a1}:0.2,{aq}:0.1)95:0.2)94:0.3,Bacteria--Pseudomonadota--Ec.WP_1@@562:0.8,Metazoa--Chordata--Hs.NP_1@@9606:0.9,Fungi--Ascomycota--Sc.NP_2@@4932:0.85);'
        (awork / 'treedir' / f'{aq}.treefile').write_text(anwk + '\n')
        r_self_arch = subprocess.run(
            [str(self.binary), '-dbpath', str(self.db / 'routinedatabase'),
             '-dir', str(awork / 'treedir'), '-don', 'Archaea', '-opt', 'Methanobacteriati',
             '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '2', '-mrn', '0', '-mdn', '0'],
            capture_output=True, text=True,
        )
        self.assertEqual(r_self_arch.returncode, 0, r_self_arch.stderr)
        arch_cand_dir = awork / 'treedir.FromArchaea_Cut70.0_WithMethanobacteriati_OutGrpSz2.trees'
        self.assertEqual(len(list(arch_cand_dir.glob('*.tree*'))) if arch_cand_dir.is_dir() else 0, 0)

    def test_4_metabolic_pathway_plotter_and_msmh_out_cohorts(self):
        sp = self.base / 'A044_Arabith_dir'
        (sp / 'compare/functional_enrichment').mkdir(parents=True)
        (sp / 'reportdir').mkdir(parents=True)
        cols = [
            '#GeneName', 'Shortname', 'Role', 'DonorNode', 'DNtime', 'ReceptorNode', 'RNtime', 'timeHGT',
            'MSMH_OUT', 'MSMH_IN', 'AI(CHE)', 'hU(CHS)', 'hBL(CHBL)', 'NodeLevel', 'OGFamily',
            'EGGNOGTerm', 'PANTHERTerm', 'SuperFamilyTerm', 'InterproscanTerm', 'GOTerm', 'KEGGTerm',
            'PfamTerm', 'KO',
        ]
        rows = [
            [
                'Viridiplantae--Streptophyta--Arabith.NP_001190623.1@@3702', 'NP_001190623.1', 'asReceptor',
                'Bacteria', '3936-4290', 'Viridiplantae', '1160-2101', '980-1160',
                'Bacteria--Chlamydiota--Simkania.WP_1@@562', 'Archaeplastida.Viridiplantae--Streptophyta--Oryza.XP_1@@35493',
                '45(100)', '80(100)', '0.3(100)', '1', 'HOG:P1', 'COG0297', 'PTHR46083 STARCH SYNTHASE 4',
                'NA', 'NA', 'GO:0019252 P:starch biosynthetic process', 'ath:AT4G18240', 'PF08323 Glyco_transf_5', 'K00703',
            ],
            [
                'Viridiplantae--Streptophyta--Arabith.NP_190485.1@@3702', 'NP_190485.1', 'asReceptor',
                'Bacteria', '3936-4290', 'Viridiplantae', '1160-2101', '950-1160',
                'Bacteria--Bacillota--Clostridium.WP_2@@2', 'Archaeplastida.Viridiplantae--Streptophyta--Oryza.XP_2@@35493',
                '50(100)', '90(100)', '0.4(100)', '1', 'HOG:P2', 'COG0469', 'PTHR11817 PYRUVATE KINASE',
                'NA', 'NA', 'GO:0006096 P:glycolytic process', 'ath:AT3G49160', 'PF00224 PK', 'K00873',
            ],
            [
                'Viridiplantae--Streptophyta--Arabith.NP_001320547.1@@3702', 'NP_001320547.1', 'asReceptor',
                'Stramenopiles', '900-1490', 'Viridiplantae', '1160-2101', '750-900',
                'Chromalveolate--Stramenopiles--Ectocarpus.XP_9@@2880', 'Archaeplastida.Viridiplantae--Streptophyta--Oryza.XP_3@@35493',
                '35(100)', '60(100)', '0.25(100)', '1', 'HOG:P3', 'KOG0322', 'PTHR11863 STEROL DESATURASE',
                'NA', 'NA', 'GO:0016126 P:sterol biosynthetic process', 'ath:AT1G02205', 'PF04116 FA_hydroxylase', 'K15404',
            ],
        ]
        buf = io.StringIO()
        w = csv.writer(buf, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        w.writerows(rows)
        (sp / 'HGT_final_info.txt').write_text(buf.getvalue())
        (sp / 'compare/functional_enrichment/KEGG.tests.tsv').write_text(
            'namespace\tterm\tname\tp_value\tq_value\n'
            'KEGG\tmap00500\tStarch and sucrose metabolism\t0.0004\t0.002\n'
            'KEGG\tmap00010\tGlycolysis / Gluconeogenesis\t0.0012\t0.005\n'
        )

        featured = select_featured_pathways(sp, max_pathways=4)
        self.assertGreaterEqual(len(featured), 3)
        self.assertIn('map00500', [p['id'] for p in featured])
        self.assertIn('map00010', [p['id'] for p in featured])

        frag = render_metabolic_pathways(sp, sp / 'reportdir', max_pathways=4)
        self.assertIn('metabolic_pathways.pdf', frag)
        self.assertTrue((sp / 'reportdir/metabolic_pathways.pdf').is_file())
        self.assertTrue((sp / 'reportdir/metabolic_pathways.svg').is_file())
        self.assertTrue((sp / 'reportdir/metabolic_pathways.points.tsv').is_file())
        self.assertIsNone(re.search(r'[\u4e00-\u9fff]', frag))

    def test_5_ex_global_families_blastp_and_sss_graceful_degradation(self):
        # Direct validate_ex_db still rejects blastp with ValueError
        with self.assertRaises(ValueError):
            egf.validate_ex_db({'engine': 'blastp', 'scheduling_version': 2})

        # Step 2 inference_hook degrades UnsupportedExEngineError cleanly to EXFamilyStatus='NA'
        from unittest.mock import patch
        w = self.base / 'blastp_step2'
        w.mkdir()
        (w / 'Query_sequences_id.txt').write_text('n__1@@3702\tg1\tp1\tf.faa\t3702\tSINGLESEQ\tHOG:H1\tNA\tNA\tTARGET\n')
        tbl = w / 'HGT_final_info.txt'
        tbl.write_text('#GeneName\tShortname\tRole\tAI(CHE)\n' 'g1\tp1\tasReceptor\t30(100)\n')
        with patch.object(egf, 'configured', return_value=True), \
                patch.object(egf, 'annotate', side_effect=egf.UnsupportedExEngineError('blastp unsupported')):
            res = egf.inference_hook(str(self.db), str(w), table=str(tbl), threads=1)
        self.assertIsNone(res)
        with tbl.open() as fh:
            rows = list(csv.DictReader(fh, delimiter='\t'))
        self.assertEqual(rows[0]['OGFamily'], 'HOG:H1')
        self.assertEqual(rows[0]['EXFamilyStatus'], 'NA')


if __name__ == '__main__':
    unittest.main()
