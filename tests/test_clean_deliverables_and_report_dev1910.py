"""End-to-end regression suite for dev19.10 clean deliverables, table schema,
offline KO resolution, [Crown-Stem] DNtime/RNtime + timeHGT consistency, and
upgraded scientific figures & interactive report.
"""
from __future__ import annotations

import csv
import hashlib
import importlib.machinery
import importlib.util
import io
import json
from pathlib import Path
import re
import sys
import tarfile
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'lib'))

import caller_steps as cs
from lib.clean_deliverables import (
    ALLOWED_ROOT_ITEMS,
    CLEAN_FINAL_COLUMNS,
    ensure_raw_inputs_for_postprocess,
)
from lib.hgt_direction import Taxonomy
from lib.ko_resolver import resolve_ko_from_annotations
from lib.sequence_logo import compute_information_matrix, render_splice_motif_logo

TIME_LOADER = importlib.machinery.SourceFileLoader('timehgt_dev1910', str(ROOT / 'blocks/timeHGT'))
TIME_SPEC = importlib.util.spec_from_loader(TIME_LOADER.name, TIME_LOADER)
TIME_MOD = importlib.util.module_from_spec(TIME_SPEC)
TIME_LOADER.exec_module(TIME_MOD)


class CleanDeliverablesAndReportDev1910Tests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.base = Path(self._tmp.name)
        self.db = self.base / 'db'
        self._build_db(self.db)

    def tearDown(self):
        self._tmp.cleanup()

    def _build_db(self, db: Path):
        td = db / 'routinedatabase/taxdump'
        td.mkdir(parents=True)
        nodes = [
            (1, 1, 'no rank'),
            (131567, 1, 'no rank'),
            (2, 131567, 'superkingdom'),
            (1224, 2, 'phylum'),
            (562, 1224, 'species'),
            (2759, 131567, 'superkingdom'),
            (33090, 2759, 'kingdom'),
            (35493, 33090, 'phylum'),
            (3702, 35493, 'species'),
            (3708, 35493, 'species'),
            (3055, 33090, 'species'),
            (5000, 2759, 'phylum'),
            (5001, 5000, 'species'),
        ]
        (td / 'nodes.dmp').write_text(''.join(f'{a}\t|\t{b}\t|\t{c}\t|\n' for a, b, c in nodes))
        (td / 'names.dmp').write_text(
            '1\t|\troot\t|\t\t|\tscientific name\t|\n'
            '131567\t|\tcellular organisms\t|\t\t|\tscientific name\t|\n'
            '2\t|\tBacteria\t|\t\t|\tscientific name\t|\n'
            '2759\t|\tEukaryota\t|\t\t|\tscientific name\t|\n'
            '33090\t|\tViridiplantae\t|\t\t|\tscientific name\t|\n'
        )
        (td / 'merged.dmp').write_text('')
        (db / 'routinedatabase/TimeLine.txt').write_text(
            '#rank\tname\ttaxonid\ttimeMYA\n'
            'no rank\tcellular organisms\t131567\t4290\n'
            'superkingdom\tBacteria\t2\t3936\n'
            'superkingdom\tEukaryota\t2759\t2101\n'
            'kingdom\tViridiplantae\t33090\t1160\n'
            'phylum\tStreptophyta\t35493\t1150\n'
            'phylum\tChromalveolate\t5000\t1490\n'
        )
        enr = db / 'routinedatabase/functional_enrichment'
        enr.mkdir(parents=True)
        for name, obj in [
            ('go.json', {'GO:0006260': {'name': 'DNA replication', 'namespace': 'biological_process', 'parents': [], 'alt': []}}),
            ('eggnog_categories.json', {'groups': {'KOG4071': {'categories': ['L'], 'name': 'GINS'}}, 'categories': {'L': 'Replication and repair'}}),
            ('kegg_pathways.json', {'genes': {'ath:AT3G60820': ['map03050']}, 'names': {'map03050': 'Proteasome'}}),
        ]:
            (enr / name).write_text(json.dumps(obj))
        (enr / 'resources.json').write_text(json.dumps({
            'files': {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in enr.glob('*.json')}
        }))

    def _populate_raw_a044_species_dir(self) -> tuple[Path, Path, Path]:
        inputs = self.base / 'inputs'
        inputs.mkdir(parents=True, exist_ok=True)
        faa = inputs / 'A044_Viridiplantae--Tracheophyta--Arabith.faa'
        gff = inputs / 'context.gff3'
        genes = ['A044_NP_001030905.1', 'A044_NP_001030914.1', 'A044_NP_001031791.1',
                 'A044_NP_191640.1', 'A044_NP_567105.1', 'A044_CORE_1.1', 'A044_CORE_2.1']
        faa.write_text(''.join(f'>{g}\n' + 'MKTW' * 20 + '\n' for g in genes + ['A044_SHORT_CONTIG_GENE.1']))
        gff.write_text(''.join(
            f'chr1\ttest\tCDS\t{i*200+1}\t{i*200+120}\t.\t+\t0\tID=cds_{i};protein_id={g}\n'
            for i, g in enumerate(genes, 1)
        ))

        sp_dir = self.base / 'work/results/A044_Viridiplantae--Tracheophyta--Arabith_dir'
        for sub in ('Compare/_kaks_tmp', 'Codon_usage/Codon_usage.blk', 'Intron/.search_cases',
                    'Functional_enrichment/annotation/.search_cases', 'HGT_direction',
                    'ex_families/abc', 'family_evidence', 'functional_annotation',
                    'reference_sequences', 'timeHGT/t1', 'alignmentdir', 'blastdir', 'treedir'):
            (sp_dir / sub).mkdir(parents=True, exist_ok=True)
        (sp_dir / '.species_postprocess_done.json').write_text('{"status":"DONE"}\n')

        full_cols = [
            '#GeneName', 'Shortname', 'Role', 'DirectionScore', 'DirectionPvalue',
            'DonorNode', 'DNtime', 'ReceptorNode', 'RNtime', 'timeHGT',
            'MSMH_OUT', 'MSMH_IN', 'AI(CHE)', 'hU(CHS)', 'hBL(CHBL)',
            'NodeLevel', 'OGFamily', 'Description', 'EGGNOGTerm', 'PANTHERTerm',
            'SuperFamilyTerm', 'InterproscanTerm', 'GOTerm', 'KEGGTerm', 'PfamTerm',
            'KO', 'ParalogRep', 'DirectionMethod', 'DirectionStatus', 'DirectionReason',
            'QueryNode', 'PartnerNode', 'DonorTaxid', 'ReceptorTaxid', 'ReferenceTree',
            'DirectionEvidence', 'DNtimeSource', 'RNtimeSource', 'DonorRepresentative',
            'TimeConstraintStatus', 'RootStatus', 'RootedTree', 'KOSource', 'KOStatus', 'KOEvidence',
        ]
        rows = [
            [
                'Viridiplantae--Tracheophyta--Arabith.A044_NP_001030905.1@@3702', 'A044_NP_001030905.1',
                'asReceptor', '1.0', 'NA', 'Bacteria.Bacteria', '3936', 'Eukaryota.Viridiplantae', '1160',
                '920-1450', 'Bacteria--Pseudomonadota--Ecoli.WP_1.1@@562',
                'Viridiplantae--Tracheophyta--Arabith.A044_NP_001030905.1@@3702',
                '45(95)', '78(95)', '2.1(95)', '1', 'HOG:B001', 'NA', 'KOG4071 Eukaryota.',
                'PTHR12772 DNA REPLICATION COMPLEX GINS PROTEIN PSF2', 'SSF158573 GINS',
                'IPR007257 GINS_Psf2.', 'GO:0006260 P:DNA replication', 'ath:AT3G60820 -.',
                'PF05916 Sld5', 'NA', 'A044_NP_001030905.1', 'native-rooted-nesting-v1',
                'conditional', 'nested_in_donor', 'taxid_33090', 'taxid_2', '2', '33090',
                'NA', 'HGT_direction/ev1.json', 'exact', 'exact',
                'Bacteria--Pseudomonadota--Ecoli.WP_1.1@@562',
                'evaluated', 'mad_unique', 'HGT_direction/rt1.rooted.nwk', 'NA', 'no_verified_mapping', 'NA',
            ],
            [
                'Viridiplantae--Tracheophyta--Arabith.A044_NP_001030914.1@@3702', 'A044_NP_001030914.1',
                'asReceptor', '0.9', 'NA', 'Eukaryota.Chromalveolate', '1490', 'Eukaryota.Viridiplantae', '1160',
                '610-1080', 'Chromalveolate--Phylum--Sp.XP_2.1@@5001',
                'Viridiplantae--Tracheophyta--Arabith.A044_NP_001030914.1@@3702',
                '32(90)', '65(90)', '1.8(90)', '1', 'HOG:B002', 'NA', 'COG0002 Bacteria.',
                'PTHR10586 PROTEASOME SUBUNIT', 'NA', 'IPR000717 Proteasome component',
                'GO:0006260 P:DNA replication', 'ath:AT3G61710 -.', 'PF01398 Jab',
                'NA', 'NA', 'native-rooted-nesting-v1', 'conditional', 'nested_in_donor',
                'taxid_33090', 'taxid_5000', '5000', '33090', 'NA', 'HGT_direction/ev2.json',
                'exact', 'exact', 'Chromalveolate--Phylum--Sp.XP_2.1@@5001',
                'evaluated', 'mad_unique', 'HGT_direction/rt2.rooted.nwk', 'NA', 'no_verified_mapping', 'NA',
            ],
            [
                'Viridiplantae--Tracheophyta--Arabith.A044_NP_001031791.1@@3702', 'A044_NP_001031791.1',
                'asReceptor', '0.85', 'NA', 'Bacteria.Bacteria', '3936', 'Eukaryota.Viridiplantae', '1160',
                '1180-1620', 'Bacteria--Pseudomonadota--Ecoli.WP_3.1@@562',
                'Viridiplantae--Tracheophyta--Arabith.A044_NP_001031791.1@@3702',
                '51(98)', '88(98)', '2.9(98)', '1', 'EXF30_20261126_000000007', 'NA', 'NA',
                'NA', 'NA', 'NA', 'GO:0006260 P:DNA replication', 'ath:AT4G35090 -.', 'NA',
                'NA', 'NA', 'native-rooted-nesting-v1', 'conditional', 'nested_in_donor',
                'taxid_33090', 'taxid_2', '2', '33090', 'NA', 'HGT_direction/ev3.json',
                'exact', 'exact', 'Bacteria--Pseudomonadota--Ecoli.WP_3.1@@562',
                'evaluated', 'mad_ambiguous', 'HGT_direction/rt3.rooted.nwk', 'NA', 'no_verified_mapping', 'NA',
            ],
        ]
        (sp_dir / 'HGT_final_info.txt').write_text(
            '\t'.join(full_cols) + '\n' + '\n'.join('\t'.join(r) for r in rows) + '\n'
        )
        (sp_dir / 'HGTids.txt').write_text('A044_NP_001030905.1\nA044_NP_001030914.1\nA044_NP_001031791.1\n')
        (sp_dir / 'COREids.txt').write_text('A044_CORE_1.1\nA044_CORE_2.1\n')
        (sp_dir / 'HGT_events.txt').write_text('A044_NP_001030905.1\nA044_NP_001030914.1\nA044_NP_001031791.1\n')
        (sp_dir / 'HGT_filtered__flanking_info').write_text(
            'gene\tUP1\tHGT\tDOWN1\n'
            'A044_NP_001030905.1\t2(A044_NP_191640.1)\t5(A044_NP_001030905.1)\t4(A044_NP_001030914.1)\n'
            'A044_NP_001030914.1\t4(A044_NP_001030905.1)\t5(A044_NP_001030914.1)\t2(A044_NP_567105.1)\n'
            'A044_NP_001031791.1\t2(A044_NP_191640.1)\t4(A044_NP_001031791.1)\t2(A044_NP_567105.1)\n'
        )
        (sp_dir / 'HGT_context_filter.tsv').write_text('gene\tstatus\treasons\nA044_NP_001030905.1\tretained\tPASS\n')
        (sp_dir / 'HGT_time_info.txt').write_text(
            '#GeneName\tShortname\tRole\tHGTtime(Mya)\n'
            'Viridiplantae--Tracheophyta--Arabith.A044_NP_001030905.1@@3702\tA044_NP_001030905.1\tasReceptor\t920-1450\n'
        )

        for idx_r, r in enumerate(rows, 1):
            gname, sname = r[0], r[1]
            nwk = f'(Bacteria--Pseudomonadota--Ecoli.WP_{idx_r}.1@@562:0.4,({gname}:0.1,Viridiplantae--Chlorophyta--Cre.XP_9@@3055:0.2)95:0.3);\n'
            (sp_dir / 'HGT_direction' / f'rt{idx_r}.rooted.nwk').write_text(nwk)
            (sp_dir / 'HGT_direction' / f'rt{idx_r}.roots.nwk').write_text(nwk)
            (sp_dir / 'HGT_direction' / f'ev{idx_r}.json').write_text(json.dumps({
                'gene': gname, 'RootStatus': r[40], 'DirectionScore': r[3],
                'RootedTree': f'HGT_direction/rt{idx_r}.rooted.nwk',
                'RootAlternatives': f'HGT_direction/rt{idx_r}.roots.nwk',
                'DirectionEvidence': f'HGT_direction/ev{idx_r}.json',
                'ReferenceTree': f'treedir/{gname}.treefile',
            }))
            (sp_dir / 'treedir' / f'{gname}.treefile').write_text(nwk)
            (sp_dir / 'alignmentdir' / f'{sname}.fas').write_text(f'>{gname}\nMKTWMKTW\n>Bacteria--Pseudomonadota--Ecoli.WP_{idx_r}.1@@562\nMKTWMKTW\n')
            (sp_dir / 'blastdir' / f'{sname}.blast.out').write_text(f'Query= {gname}\n>Bacteria--Pseudomonadota--Ecoli.WP_{idx_r}.1@@562\n Score = 210 bits\n')

        # Compare + Codon_usage + Intron + Functional_enrichment
        (sp_dir / 'Compare/protein_loci.tsv').write_text(
            'protein_id\tlocus\n'
            'A044_NP_001030905.1\tL1\nA044_NP_001030914.1\tL2\nA044_NP_001031791.1\tL3\n'
            'A044_CORE_1.1\tL4\nA044_CORE_2.1\tL5\n'
        )
        (sp_dir / 'Compare/gene_features.tsv').write_text(
            'gene_id\ttype\tcds_gc\tprot_len\tpfam_n\tdnds\tintron_n\n'
            'A044_NP_001030905.1\tprohgt\t0.46\t280\t2\t0.24\t3\n'
            'A044_NP_001030914.1\teukhgt\t0.44\t310\t1\t0.18\t5\n'
            'A044_NP_001031791.1\tprohgt\t0.49\t260\t2\t0.39\t2\n'
            'A044_CORE_1.1\tcore\t0.43\t350\t2\tNA\t6\n'
            'A044_CORE_2.1\tcore\t0.42\t340\t3\tNA\t7\n'
        )
        (sp_dir / 'Compare/mmsh_features.tsv').write_text(
            'gene_id\tmmsh_name\tcds_gc\tprot_len\tpfam_n\tintron_n\n'
            'A044_NP_001030905.1\tBacteria--Pseudomonadota--Ecoli.WP_1.1@@562\t0.55\t275\t2\t0\n'
            'A044_NP_001030914.1\tChromalveolate--Phylum--Sp.XP_2.1@@5001\t0.51\t305\t1\t4\n'
            'A044_NP_001031791.1\tBacteria--Pseudomonadota--Ecoli.WP_3.1@@562\t0.57\t258\t2\t0\n'
        )
        (sp_dir / 'Compare/comparison_summary.tsv').write_text('feature\tprohgt\teukhgt\tcore\ncds_gc\t0.475\t0.44\t0.425\n')
        (sp_dir / 'Compare/_kaks_tmp/junk.txt').write_text('temp cache\n')

        (sp_dir / 'Codon_usage/Codon_usage.id_links.txt').write_text(
            'A044_NP_001030905.1\tp_1\nA044_NP_001030914.1\tp_2\nA044_NP_001031791.1\tp_3\n'
            'A044_CORE_1.1\tp_4\nA044_CORE_2.1\tp_5\n'
        )
        (sp_dir / 'Codon_usage/Codon_usage_results.txt').write_text(
            'title\tCAI\tCBI\tFop\tNc\tGC3s\tGC\tGravy\tAromo\n'
            'p_1_x\t0.21\t0.05\t0.41\t52.1\t0.45\t0.46\t-0.2\t0.08\n'
            'p_2_x\t0.25\t0.08\t0.45\t49.3\t0.42\t0.44\t-0.1\t0.09\n'
            'p_3_x\t0.19\t0.03\t0.39\t54.0\t0.48\t0.49\t-0.3\t0.07\n'
            'p_4_x\t0.28\t0.12\t0.49\t47.2\t0.40\t0.43\t-0.15\t0.08\n'
            'p_5_x\t0.29\t0.13\t0.50\t46.8\t0.39\t0.42\t-0.12\t0.09\n'
        )
        (sp_dir / 'Codon_usage/MMSH_codon_features.tsv').write_text(
            'gene_id\tmmsh_name\tCAI\tCBI\tFop\tNc\tGC3s\tGC\tGravy\tAromo\n'
            'A044_NP_001030905.1\tBacteria--Pseudomonadota--Ecoli.WP_1.1@@562\t0.16\t-0.02\t0.35\t56.2\t0.61\t0.55\t-0.22\t0.07\n'
            'A044_NP_001030914.1\tChromalveolate--Phylum--Sp.XP_2.1@@5001\t0.22\t0.04\t0.42\t51.0\t0.52\t0.51\t-0.18\t0.08\n'
        )
        (sp_dir / 'Codon_usage/Codon_usage.blk/junk.log').write_text('codonw log\n')

        (sp_dir / 'Intron/context.intron_feature.tsv').write_text(
            'intron_id\tprotein_id\ttype\tsplice_type\tgc_content\tlength\tfirst_10bp\tlast_10bp\tphase\tppt_score\tbranch_point\trel_position\tself_hits\texon\tintergenic\n'
            'i1\tA044_NP_001030905.1\tprohgt\tGT-AG\t34.5\t115\tGTAAGTCTCT\tTTTTTTGCAG\t0\t0.65\tCTAAT\t0.35\t0\t0\t0\n'
            'i2\tA044_NP_001030914.1\teukhgt\tGT-AG\t33.1\t140\tGTAAGTTTAA\tCTCTTTGCAG\t1\t0.68\tCTAAC\t0.52\t0\t0\t0\n'
            'i3\tA044_NP_001031791.1\tprohgt\tGT-AG\t35.2\t98\tGTAAGTACGT\tTTCTTTGCAG\t0\t0.62\tCTAAT\t0.44\t0\t0\t0\n'
            'i4\tA044_CORE_1.1\tcore\tGT-AG\t32.8\t125\tGTAAGTAATT\tTTTTCTGCAG\t0\t0.70\tCTAAT\t0.40\t0\t0\t0\n'
            'i5\tA044_CORE_2.1\tcore\tGT-AG\t32.0\t132\tGTAAGTTCTT\tTCTTCTGCAG\t2\t0.72\tCTGAT\t0.60\t0\t0\t0\n'
        )
        (sp_dir / 'Intron/context.intron_summary.tsv').write_text('type\ttotal_genes\tavg_length\nprohgt\t2\t106.5\neukhgt\t1\t140.0\ncore\t2\t128.5\n')
        (sp_dir / 'Intron/context.intron.blast').write_text('huge blast intermediate\n')
        (sp_dir / 'Intron/context.intron.fas').write_text('>i1\nGTAAGT\n')

        ann_dir = sp_dir / 'Functional_enrichment/annotation'
        q_faa = ann_dir / 'queries.faa'
        q_faa.write_text('>q000000\nMKTW\n')
        hits_tsv = ann_dir / 'hits.tsv'
        hits_tsv.write_text('q000000\tsp|Q9C7A8|PSF2_ARATH\t9.8e-134\t375.0\t100.0\t191\t191\t210\n')
        ann_rep = {
            'status': 'DONE',
            'query': {'path': str(q_faa), 'sha256': hashlib.sha256(q_faa.read_bytes()).hexdigest()},
            'hits': {'path': str(hits_tsv), 'sha256': hashlib.sha256(hits_tsv.read_bytes()).hexdigest()},
            'records': [
                {
                    'query': 'A044_NP_001030905.1', 'sequence_sha256': 's1', 'status': 'mapped_hit',
                    'hit': {'accession': 'Q9C7A8', 'subject': 'sp|Q9C7A8|PSF2_ARATH', 'evalue': 9.8e-134,
                            'bitscore': 375.0, 'identity_pct': 100.0, 'title': 'DNA replication complex GINS protein PSF2'},
                    'terms': {'GOTerm': 'GO:0006260 P:DNA replication', 'EGGNOGTerm': 'KOG4071', 'KEGGTerm': 'ath:AT3G60820 -.'},
                },
                {'query': 'A044_NP_001030914.1', 'sequence_sha256': 's2', 'status': 'mapped_hit',
                 'hit': {'accession': 'P25786', 'subject': 'sp|P25786|PSA1_ARATH', 'evalue': 1.2e-90, 'bitscore': 280.0, 'identity_pct': 84.0},
                 'terms': {'GOTerm': 'GO:0006260 P:DNA replication', 'EGGNOGTerm': 'NA', 'KEGGTerm': 'ath:AT3G60820 -.'}},
                {'query': 'A044_NP_001031791.1', 'sequence_sha256': 's3', 'status': 'no_hit', 'hit': None,
                 'terms': {'GOTerm': 'NA', 'EGGNOGTerm': 'NA', 'KEGGTerm': 'ath:AT3G60820 -.'}},
                {'query': 'A044_CORE_1.1', 'sequence_sha256': 's4', 'status': 'mapped_hit',
                 'hit': {'accession': 'Q00001', 'subject': 'sp|Q00001|CORE1', 'evalue': 1e-80, 'bitscore': 250.0, 'identity_pct': 90.0},
                 'terms': {'GOTerm': 'GO:0006260 P:DNA replication', 'EGGNOGTerm': 'KOG4071', 'KEGGTerm': 'ath:AT3G60820 -.'}},
                {'query': 'A044_CORE_2.1', 'sequence_sha256': 's5', 'status': 'no_hit', 'hit': None,
                 'terms': {'GOTerm': 'NA', 'EGGNOGTerm': 'NA', 'KEGGTerm': 'NA'}},
            ],
        }
        (ann_dir / 'annotation_report.json').write_text(json.dumps(ann_rep))
        from lib.functional_enrichment import analyze as run_enrichment
        with patch.dict('os.environ', {'HGTSTART_ENRICHMENT_OFFLINE': '1'}):
            run_enrichment(sp_dir, self.db / 'routinedatabase/functional_enrichment')

        return sp_dir, faa, gff

    def test_1_nine_clean_root_items_prefix_stripping_32col_schema_and_report_figures(self):
        sp_dir, faa, gff = self._populate_raw_a044_species_dir()
        sp_args = SimpleNamespace(
            workdir=str(sp_dir), fl=str(faa), gff3=str(gff), gtf=None, gff=None,
            gnm='', db=str(self.db), th=1, pj=1, is_species_deliverable_dir=True,
        )
        cs.step5_visualization(sp_args)

        # 1. Root contains ONLY the exact 9 clean deliverables (zero hidden files or cache dirs!)
        self.assertEqual(set(p.name for p in sp_dir.iterdir()), ALLOWED_ROOT_ITEMS)
        self.assertTrue((sp_dir / 'reportdir').is_dir())
        self.assertTrue((sp_dir / 'compare/intron').is_dir())
        self.assertTrue((sp_dir / 'compare/codonusage').is_dir())
        self.assertTrue((sp_dir / 'compare/functional_enrichment').is_dir())

        # 2. HGT_final_info.txt has exact 32-column schema ending at DonorRepresentative & zero A044_ residue
        lines = (sp_dir / 'HGT_final_info.txt').read_text().splitlines()
        hdr = lines[0].split('\t')
        self.assertEqual(hdr, CLEAN_FINAL_COLUMNS)
        self.assertEqual(len(hdr), 32)
        self.assertEqual(hdr[-1], 'DonorRepresentative')
        for forbidden in ('DirectionScore', 'DirectionPvalue', 'Description',
                          'DirectionMethod', 'DirectionStatus', 'DNtimeSource', 'RNtimeSource',
                          'TimeConstraintStatus', 'KOSource', 'KOStatus', 'KOEvidence'):
            self.assertNotIn(forbidden, hdr)

        rows = list(csv.DictReader(io.StringIO('\n'.join(lines) + '\n'), delimiter='\t'))
        self.assertEqual([r['Shortname'] for r in rows],
                         ['NP_001030905.1', 'NP_001030914.1', 'NP_001031791.1'])
        self.assertNotIn('A044_', (sp_dir / 'HGT_final_info.txt').read_text())
        self.assertNotIn('A044_', (sp_dir / 'HGTids.txt').read_text())
        self.assertNotIn('A044_', (sp_dir / 'COREids.txt').read_text())

        # 3. KO, ReferenceTree, and [Crown-Stem] DNtime/RNtime populated & verified
        self.assertTrue(all(re.fullmatch(r'K\d{5}(?:;K\d{5})*', r['KO']) for r in rows), rows)
        self.assertEqual(rows[0]['DNtime'], '3936-4290')
        self.assertEqual(rows[0]['RNtime'], '1160-2101')
        self.assertEqual(rows[1]['DNtime'], '1490-2101')
        with tarfile.open(sp_dir / 'treedir.tar.gz', 'r:gz') as tar:
            tree_members = set(tar.getnames())
            for r in rows:
                self.assertTrue(r['ReferenceTree'].startswith('treedir.tar.gz::treedir/'))
                member_rel = r['ReferenceTree'].split('::', 1)[1]
                self.assertIn(member_rel, tree_members)
                nwk_bytes = tar.extractfile(member_rel).read().decode()
                self.assertNotIn('A044_', nwk_bytes)

        # 4. HGT_report.html checks: zero 'singleton', real Description & Swiss-Prot, all 3 upgraded plots, 0 dead links
        report_html = (sp_dir / 'HGT_report.html').read_text()
        self.assertNotIn('singleton', report_html.lower())
        self.assertNotIn('A044_', report_html)
        self.assertNotIn('HGT_direction', report_html)
        self.assertIn('Focal HGT candidate', report_html)
        self.assertIn('Co-localized HGT / shared locus', report_html)
        self.assertIn('compare_adaptive_evolution.pdf', report_html)
        self.assertIn('codon_four_group.pdf', report_html)
        self.assertIn('intron_splice_motif.pdf', report_html)

        m = re.search(r'<script type="application/json" id="hgt-data">(.*?)</script>', report_html, re.S)
        self.assertIsNotNone(m)
        payload = json.loads(m.group(1))
        self.assertEqual(len(payload['rows']), 3)
        self.assertTrue(all(r['Description'] not in ('', 'NA') for r in payload['rows']))
        self.assertEqual(payload['rows'][0]['SwissProtAccession'], 'Q9C7A8')
        self.assertIn('Q9C7A8', payload['rows'][0]['SwissProtDisplay'])
        self.assertTrue(all(payload['trees'][r['Shortname']]['newick'] for r in payload['rows']))
        for r in payload['rows']:
            sname = r['Shortname']
            gname = r['GeneName']
            nwk = payload['trees'][sname]['newick']
            self.assertNotIn('A044_', nwk)
            tips = [t.strip().strip("'\"") for t in re.findall(r'[(,]([^():,;]+):', nwk)]
            self.assertTrue(
                any(t == gname or t.split('@@')[0].endswith('.' + sname) for t in tips),
                f'Focal query {sname} ({gname}) not highlighted in {tips}',
            )
            ev_links = payload['evidenceLinks'].get(sname, {})
            self.assertIn('DirectionEvidence', ev_links)
            self.assertIn('RootedTree', ev_links)
            self.assertIn('RootAlternatives', ev_links)
            for lk, rel_u in ev_links.items():
                self.assertTrue((sp_dir / unquote(rel_u)).is_file(), f'Broken evidenceLink {lk}: {rel_u}')

        # Every relative link in HGT_report.html must resolve to an existing file!
        for attr_m in re.finditer(r'\b(?:href|src)=["\']([^"\']+)["\']', report_html):
            u = urlsplit(attr_m.group(1))
            if not u.path or u.scheme or u.netloc:
                continue
            resolved = (sp_dir / unquote(u.path)).resolve()
            self.assertTrue(resolved.is_file(), f'Broken link in HGT_report.html: {attr_m.group(1)} -> {resolved}')

    def test_2_force_idempotent_rerun_and_coreids_gff_hygiene(self):
        sp_dir, faa, gff = self._populate_raw_a044_species_dir()
        # Inject an overlapping HGT ID and a <10kb short-contig non-GFF gene into COREids.txt
        (sp_dir / 'COREids.txt').write_text(
            'A044_CORE_1.1\nA044_CORE_2.1\nA044_NP_001030905.1\nA044_SHORT_CONTIG_GENE.1\n'
        )
        sp_args = SimpleNamespace(
            workdir=str(sp_dir), fl=str(faa), gff3=str(gff), gtf=None, gff=None,
            gnm='', db=str(self.db), th=1, pj=1, is_species_deliverable_dir=True,
        )
        ensure_raw_inputs_for_postprocess(sp_args)
        self.assertEqual((sp_dir / 'COREids.txt').read_text().splitlines(), ['A044_CORE_1.1', 'A044_CORE_2.1'])

        cs.step5_visualization(sp_args)
        first_table = (sp_dir / 'HGT_final_info.txt').read_text()

        # Simulate a second `--force` species postprocess rerun on the already-cleaned directory
        ensure_raw_inputs_for_postprocess(sp_args)
        self.assertEqual((sp_dir / 'HGTids.txt').read_text().splitlines()[0], 'A044_NP_001030905.1')
        cs.step5_visualization(sp_args)
        self.assertEqual(set(p.name for p in sp_dir.iterdir()), ALLOWED_ROOT_ITEMS)
        self.assertEqual((sp_dir / 'HGT_final_info.txt').read_text(), first_table)
        rerun_html = (sp_dir / 'HGT_report.html').read_text()
        self.assertNotIn('A044_', rerun_html)
        self.assertNotIn('HGT_direction', rerun_html)

    def test_3_timehgt_inparalog_cherry_tolerance_and_coexistence_ceiling(self):
        tx = Taxonomy.load(self.db)
        tl, _ = TIME_MOD.load_timeline(self.db / 'routinedatabase/TimeLine.txt', tx)
        # Viridiplantae (33090) has Cre@@3055 on one basal branch and (Ath@@3702, (BnaA@@3708, BnaC@@3708)) on the other
        nwk = '(Ecoli@@562:2.0,(Cre@@3055:1.0,(Ath@@3702:0.5,(BnaA@@3708:0.1,BnaC@@3708:0.1)99:0.4)95:0.5)98:1.0);'
        root, _ = TIME_MOD.parse_newick(nwk)
        ann = TIME_MOD.annotate_taxa(root, tx)
        event = {'GeneName': 'Ath@@3702', 'Role': 'asReceptor', 'DonorTaxid': '2', 'ReceptorTaxid': '33090'}
        _, donor_tips, rec_tips = TIME_MOD.recipient_branch(root, event, tx, ann)
        accepted, _ = TIME_MOD.calibration_candidates(root, tx, tl, ann, donor_tips, rec_tips)
        acc_taxids = {r['taxid'] for r in accepted}
        self.assertIn('33090', acc_taxids, 'Viridiplantae crown must be accepted despite Bna in-paralog cherry!')
        self.assertIn('35493', acc_taxids, 'Streptophyta crown must be accepted despite Bna in-paralog cherry!')

        _, _, dn_fmt = TIME_MOD.lineage_age_bounds('2', tx, tl)
        _, _, rn_fmt = TIME_MOD.lineage_age_bounds('33090', tx, tl)
        self.assertEqual(dn_fmt, '3936-4290')
        self.assertEqual(rn_fmt, '1160-2101')

    def test_4_offline_ko_and_shannon_information_sequence_logo(self):
        ko, src, _, _ = resolve_ko_from_annotations(kegg_term='ath:AT3G60820 -.')
        self.assertEqual(ko, 'K02732')
        self.assertIn('offline', src)
        ko_na, _, st_na, _ = resolve_ko_from_annotations(kegg_term='NA', go_term='NA')
        self.assertEqual((ko_na, st_na), ('NA', 'no_verified_mapping'))

        seqs = ['GTAAGTAAAA'] * 120
        n, freqs, bits = compute_information_matrix(seqs, width=6, from_start=True)
        self.assertEqual(n, 120)
        self.assertAlmostEqual(bits[0], 2.0, places=4)
        self.assertAlmostEqual(bits[1], 2.0, places=4)
        self.assertEqual(freqs[0]['G'], 1.0)
        self.assertEqual(freqs[1]['T'], 1.0)

        uniform = ['ACGTACGTAC'] * 30 + ['CGTACGTACG'] * 30 + ['GTACGTACGT'] * 30 + ['TACGTACGTA'] * 30
        _, _, ubits = compute_information_matrix(uniform, width=6, from_start=True)
        self.assertTrue(all(b < 1e-6 for b in ubits))

        out_svg = self.base / 'logo_test.svg'
        svg_p, _, srows = render_splice_motif_logo([('CORE', seqs), ('HGT (all)', seqs)], str(out_svg))
        self.assertTrue(Path(svg_p).is_file())
        self.assertTrue(out_svg.with_suffix('.pdf').is_file())
        self.assertTrue(out_svg.with_suffix('.png').is_file())
        self.assertTrue(out_svg.with_suffix('.points.tsv').is_file())
        self.assertEqual(len(srows), 2)

    def test_5_family_flow_force_config_and_idempotent_query_orthology_publish(self):
        import lib.family_flow as ff
        import lib.query_orthology as qo

        a_false = SimpleNamespace(db='/db', fl='a.faa', th=4, pj=1, force=False, resume=False)
        a_true = SimpleNamespace(db='/db', fl='a.faa', th=16, pj=2, force=True, resume=True)
        self.assertEqual(ff.config(a_false, 'multiseqs'), ff.config(a_true, 'multiseqs'))

        state = self.base / 'qo_state'
        dest = self.base / 'qo_dest'
        fam0 = state / 'families/0'
        fam0.mkdir(parents=True, exist_ok=True)
        (fam0 / 'query_orthology.json').write_text(json.dumps({
            'status': 'single_query',
            'groups': [['n__0@@3702']],
            'orthology_groups': [['n__0@@3702']],
            'inferred': ['n__0@@3702'],
            'tree': None,
        }))
        (dest / 'query_orthology').mkdir(parents=True, exist_ok=True)
        (dest / 'query_orthology/stale.txt').write_text('old\n')
        data = {
            'query_orthology': {'method': 'test'},
            'families': [['HOG1', ['n__0@@3702']]],
        }
        rows = {
            'n__0@@3702': ['n__0@@3702', 'Arabith.NP_1@@3702', 'NP_1', 'a.faa', 'NP_1', 'MULTI', 'HOG1', 'NA', 'NA', 'TARGET'],
        }
        qo.publish(state, data, dest, rows)
        self.assertFalse((dest / 'query_orthology/stale.txt').exists())
        self.assertTrue((dest / 'query_orthology/provenance.json').is_file())
        # Second rerun must also succeed without FileExistsError
        qo.publish(state, data, dest, rows)
        self.assertTrue((dest / 'query_orthology/members.tsv').is_file())


if __name__ == '__main__':
    unittest.main()
