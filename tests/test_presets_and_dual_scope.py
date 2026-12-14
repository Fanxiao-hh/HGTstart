"""Unit tests for calibrated stringency presets (-preset M1..M4) and
taxon-agnostic Dual-Scope Cohort-LCA consolidation (lib/presets.py & lib/dual_scope.py).
"""
from __future__ import annotations

import copy
import importlib.machinery
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
LIB = ROOT / 'lib'
if str(LIB) not in sys.path:
    sys.path.insert(0, str(LIB))

import presets
import dual_scope
import caller_steps as cs


def _load_caller(rel_path: str, mod_name: str):
    target = ROOT / rel_path
    loader = importlib.machinery.SourceFileLoader(mod_name, str(target))
    spec = importlib.util.spec_from_loader(mod_name, loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


def _write_mini_taxdump(taxdump_dir: Path) -> None:
    """Create a minimal patched NCBI taxdump spanning Bacteria, Plants, Fungi & Animals."""
    taxdump_dir.mkdir(parents=True, exist_ok=True)
    # Nodes:
    # 1 (root) -> 131567 (cellular organisms)
    #   -> 2 (Bacteria) -> 1224 (Pseudomonadota) -> 562 (Escherichia coli)
    #                   -> 1239 (Bacillota)      -> 1423 (Bacillus subtilis)
    #   -> 2759 (Eukaryota)
    #      -> 243 (Archaeplastida)
    #         -> 33090 (Viridiplantae)
    #            -> 35493 (Streptophyta) -> 3702 (Arabidopsis thaliana)
    #            -> 3041 (Chlorophyta)   -> 3055 (Chlamydomonas reinhardtii)
    #         -> 2763 (Rhodophyta)       -> 45157 (Cyanidioschyzon merolae)
    #         -> 38254 (Glaucocystophyceae) -> 2762 (Cyanophora paradoxa)
    #      -> 4751 (Fungi)
    #         -> 4890 (Ascomycota)       -> 4932 (Saccharomyces cerevisiae)
    #         -> 5204 (Basidiomycota)    -> 5270 (Ustilago maydis)
    #      -> 33208 (Metazoa)
    #         -> 6656 (Arthropoda)       -> 224129 (Agrilus planipennis)
    #         -> 7711 (Chordata)         -> 7955 (Danio rerio)
    nodes = [
        (1, 1, 'no rank'),
        (131567, 1, 'no rank'),
        (2, 131567, 'superkingdom'),
        (1224, 2, 'phylum'),
        (562, 1224, 'species'),
        (1239, 2, 'phylum'),
        (1423, 1239, 'species'),
        (2759, 131567, 'superkingdom'),
        (243, 2759, 'clade'),
        (33090, 243, 'kingdom'),
        (35493, 33090, 'phylum'),
        (3702, 35493, 'species'),
        (3041, 33090, 'phylum'),
        (3055, 3041, 'species'),
        (2763, 243, 'clade'),
        (45157, 2763, 'species'),
        (38254, 243, 'class'),
        (2762, 38254, 'species'),
        (4751, 2759, 'kingdom'),
        (4890, 4751, 'phylum'),
        (4932, 4890, 'species'),
        (5204, 4751, 'phylum'),
        (5270, 5204, 'species'),
        (33208, 2759, 'kingdom'),
        (6656, 33208, 'phylum'),
        (224129, 6656, 'species'),
        (7711, 33208, 'phylum'),
        (7955, 7711, 'species'),
    ]
    names = {
        1: 'root',
        131567: 'cellular organisms',
        2: 'Bacteria',
        1224: 'Pseudomonadota',
        562: 'Escherichia coli',
        1239: 'Bacillota',
        1423: 'Bacillus subtilis',
        2759: 'Eukaryota',
        243: 'Archaeplastida',
        33090: 'Viridiplantae',
        35493: 'Streptophyta',
        3702: 'Arabidopsis thaliana',
        3041: 'Chlorophyta',
        3055: 'Chlamydomonas reinhardtii',
        2763: 'Rhodophyta',
        45157: 'Cyanidioschyzon merolae',
        38254: 'Glaucocystophyceae',
        2762: 'Cyanophora paradoxa',
        4751: 'Fungi',
        4890: 'Ascomycota',
        4932: 'Saccharomyces cerevisiae',
        5204: 'Basidiomycota',
        5270: 'Ustilago maydis',
        33208: 'Metazoa',
        6656: 'Arthropoda',
        224129: 'Agrilus planipennis',
        7711: 'Chordata',
        7955: 'Danio rerio',
    }
    with (taxdump_dir / 'nodes.dmp').open('w', encoding='utf-8') as f:
        for tid, pid, rank in nodes:
            f.write(f'{tid}\t|\t{pid}\t|\t{rank}\t|\t\n')
    with (taxdump_dir / 'names.dmp').open('w', encoding='utf-8') as f:
        for tid, sci in names.items():
            f.write(f'{tid}\t|\t{sci}\t|\t\t|\tscientific name\t|\n')
    with (taxdump_dir / 'merged.dmp').open('w', encoding='utf-8') as f:
        f.write('999999\t|\t3702\t|\n')


class TestPresetsAndDualScope(unittest.TestCase):

    def test_1_preset_cli_parsing_overrides_and_backward_compat(self):
        """All 4 callers parse -preset M1..M4 cleanly, honor CLI overrides, and keep 0.0 defaults when omitted."""
        callers = [
            ('callers/singleseq', 'c_singleseq', ['-fl', 'a.faa', '-db', '/db', '-id', '3702', '-target', 'g1']),
            ('callers/multiseqs', 'c_multiseqs', ['-fl', 'a.faa,b.faa', '-db', '/db', '-id', '3702,3055', '-target', 't.txt']),
            ('callers/singlegenome', 'c_singlegenome', ['-fl', 'a.faa', '-db', '/db', '-id', '224129']),
            ('callers/multigenomes', 'c_multigenomes', ['-fl', 'a.faa,b.faa', '-db', '/db', '-id', '3702,3055']),
        ]
        for rel, mod_name, base_argv in callers:
            mod = _load_caller(rel, mod_name)

            # 1. Default without -preset: 100% backward-compatible 0.0 & dual_scope='off'
            a_def = mod.parse_args(list(base_argv))
            self.assertIsNone(a_def.preset)
            self.assertEqual((a_def.minAI, a_def.minHU, a_def.minHBL, a_def.minCH), (0.0, 0.0, 0.0, 0.0))
            self.assertEqual(a_def.dual_scope, 'off')

            # 2. -preset M1..M4 exact calibrated thresholds
            a_m1 = mod.parse_args(list(base_argv) + ['-preset', 'M1'])
            self.assertEqual((a_m1.preset, a_m1.minAI, a_m1.minHU, a_m1.minHBL, a_m1.minCH, a_m1.dual_scope),
                             ('M1', 0.0, 0.0, 1.0, 0.0, 'auto'))

            a_m2 = mod.parse_args(list(base_argv) + ['--preset', 'm2'])
            self.assertEqual((a_m2.preset, a_m2.minAI, a_m2.minHU, a_m2.minHBL, a_m2.minCH, a_m2.dual_scope),
                             ('M2', 0.0, 20.0, 0.0, 50.0, 'auto'))

            a_m3 = mod.parse_args(list(base_argv) + ['-preset', 'M3'])
            self.assertEqual((a_m3.preset, a_m3.minAI, a_m3.minHU, a_m3.minHBL, a_m3.minCH, a_m3.dual_scope),
                             ('M3', 10.0, 25.0, 0.0, 0.0, 'auto'))

            a_m4 = mod.parse_args(list(base_argv) + ['-preset', 'M4'])
            self.assertEqual((a_m4.preset, a_m4.minAI, a_m4.minHU, a_m4.minHBL, a_m4.minCH, a_m4.dual_scope),
                             ('M4', 45.0, 70.0, 1.0, 80.0, 'off'))

            # 3. Explicit CLI overrides take strict precedence over preset values
            a_ovr = mod.parse_args(list(base_argv) + ['-preset', 'M3', '-minAI', '5', '-minHU', '10', '-minHBL', '0.5', '-minCH', '50', '-dual-scope', 'off'])
            self.assertEqual((a_ovr.minAI, a_ovr.minHU, a_ovr.minHBL, a_ovr.minCH, a_ovr.dual_scope),
                             (5.0, 10.0, 0.5, 50.0, 'off'))

    def test_2_compute_cohort_lca_across_clades_and_singlegenome_invariance(self):
        """Taxon-agnostic LCA resolves multi-species clades while returning None for N=1 or Eukaryota-wide mixes."""
        with tempfile.TemporaryDirectory() as td:
            db_root = Path(td) / 'db'
            _write_mini_taxdump(db_root / 'routinedatabase' / 'taxdump')

            # Viridiplantae cohort (Arabidopsis 3702 + Chlamydomonas 3055) -> Viridiplantae (33090)
            lca_vir = presets.compute_cohort_lca(['3702', '3055'], str(db_root))
            self.assertIsNotNone(lca_vir)
            self.assertEqual((lca_vir.taxid, lca_vir.name), (33090, 'Viridiplantae'))

            # Pan-Archaeplastida cohort (3702 + 3055 + Rhodophyta 45157 + Glaucophyta 2762) -> Archaeplastida (243)
            lca_arch = presets.compute_cohort_lca(['3702', '3055', '45157', '2762'], str(db_root))
            self.assertIsNotNone(lca_arch)
            self.assertEqual((lca_arch.taxid, lca_arch.name), (243, 'Archaeplastida'))

            # Fungi cohort (4932 + 5270) -> Fungi (4751)
            lca_fun = presets.compute_cohort_lca([4932, 5270], str(db_root))
            self.assertEqual((lca_fun.taxid, lca_fun.name), (4751, 'Fungi'))

            # Metazoa cohort (Agrilus 224129 + Danio 7955) -> Metazoa (33208)
            lca_met = presets.compute_cohort_lca([224129, 7955], str(db_root))
            self.assertEqual((lca_met.taxid, lca_met.name), (33208, 'Metazoa'))

            # Bacterial multi-phylum cohort (562 + 1423) -> Bacteria (2)
            lca_bac = presets.compute_cohort_lca([562, 1423], str(db_root))
            self.assertEqual((lca_bac.taxid, lca_bac.name), (2, 'Bacteria'))

            # Singlegenome invariance (Agrilus planipennis N=1, or merged alias 999999 + 3702 -> 1 species!) -> None
            self.assertIsNone(presets.compute_cohort_lca(['224129'], str(db_root)))
            self.assertIsNone(presets.compute_cohort_lca(['999999', '3702'], str(db_root)))

            # Cross-kingdom Eukaryota mix (Plant 3702 + Animal 224129 -> Eukaryota 2759) -> None (too broad!)
            self.assertIsNone(presets.compute_cohort_lca(['3702', '224129'], str(db_root)))

            # Cross-domain cellular organisms mix (Plant 3702 + Bacteria 562 -> 131567) -> None
            self.assertIsNone(presets.compute_cohort_lca(['3702', '562'], str(db_root)))

    def test_3_multispecies_noncore_subgroup_gate(self):
        """Only pure non-CORE subgroups spanning >=2 cohort species receive Cohort-LCA prefilter masking."""
        qid_rows = {
            'n__0@@3702': ['n__0@@3702', 'Plant.A.AT_AIH@@3702', 'AT_AIH'],
            'n__1@@3055': ['n__1@@3055', 'Plant.B.CR_AIH@@3055', 'CR_AIH'],
            'n__2@@3702': ['n__2@@3702', 'Plant.A.AT_CORE@@3702', 'AT_CORE'],
            'n__3@@3055': ['n__3@@3055', 'Plant.B.CR_CORE@@3055', 'CR_CORE'],
        }
        cohort_tids = {3702, 3055}
        core_nids = {'n__2@@3702'}

        # 2 cohort species, 0 CORE -> True
        self.assertTrue(dual_scope.is_multispecies_noncore_subgroup(
            ['n__0@@3702', 'n__1@@3055'], qid_rows, cohort_tids, core_nids
        ))
        # Contains 1 CORE member -> False (strictly guarded!)
        self.assertFalse(dual_scope.is_multispecies_noncore_subgroup(
            ['n__0@@3702', 'n__1@@3055', 'n__2@@3702'], qid_rows, cohort_tids, core_nids
        ))
        # Single species only -> False (already handled by Scope 1)
        self.assertFalse(dual_scope.is_multispecies_noncore_subgroup(
            ['n__0@@3702'], qid_rows, cohort_tids, core_nids
        ))

    def test_4_end_to_end_dual_scope_lca_consolidation_and_core_protection(self):
        """Scope 2 Cohort-LCA pass rescues pan-cohort ancient HGTs missed by Scope 1 while blocking CORE leakage."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db_root = root / 'db'
            _write_mini_taxdump(db_root / 'routinedatabase' / 'taxdump')

            workdir = root / 'work'
            (workdir / 'treedir').mkdir(parents=True)
            (workdir / 'groups').mkdir(parents=True)
            (workdir / 'spA_dir').mkdir(parents=True)
            (workdir / 'spB_dir').mkdir(parents=True)

            # Query_sequences_id.txt:
            # 1) AT_RECENT (3702 only) -> already retained in Scope 1
            # 2) AT_AIH (3702) + CR_AIH (3055) -> multi-species ancient pan-Viridiplantae HGT missed in Scope 1
            # 3) AT_CORE (3702) + CR_CORE (3055) -> multi-species BUSCO CORE family (MUST NEVER enter Scope 2!)
            qid_lines = [
                'n__0@@3702\tViridiplantae--Streptophyta--Arabidopsis.AT_RECENT@@3702\tAT_RECENT\tspA.faa\t3702\tNA\tMAAA\tNA',
                'n__1@@3702\tViridiplantae--Streptophyta--Arabidopsis.AT_AIH@@3702\tAT_AIH\tspA.faa\t3702\tNA\tMAAA\tNA',
                'n__2@@3055\tViridiplantae--Chlorophyta--Chlamydomonas.CR_AIH@@3055\tCR_AIH\tspB.faa\t3055\tNA\tMAAA\tNA',
                'n__3@@3702\tViridiplantae--Streptophyta--Arabidopsis.AT_CORE@@3702\tAT_CORE\tspA.faa\t3702\tNA\tMAAA\tNA',
                'n__4@@3055\tViridiplantae--Chlorophyta--Chlamydomonas.CR_CORE@@3055\tCR_CORE\tspB.faa\t3055\tNA\tMAAA\tNA',
            ]
            (workdir / 'Query_sequences_id.txt').write_text('\n'.join(qid_lines) + '\n', encoding='utf-8')
            (workdir / 'Database_sequences_id.txt').write_text('', encoding='utf-8')

            # Step-0 CORE markers
            (workdir / 'spA_dir' / 'COREids.txt').write_text('AT_CORE\n', encoding='utf-8')
            (workdir / 'spB_dir' / 'COREids.txt').write_text('CR_CORE\n', encoding='utf-8')

            # groups.tsv
            groups_lines = [
                '0\tn__0@@3702\tn__0@@3702\t0',
                '1\tn__1@@3702\tn__1@@3702,n__2@@3055\t1',
                '2\tn__3@@3702\tn__3@@3702,n__4@@3055\t2',
            ]
            (workdir / 'groups' / 'groups.tsv').write_text('\n'.join(groups_lines) + '\n', encoding='utf-8')

            # Treefiles
            t_recent = 'Viridiplantae--Streptophyta--Arabidopsis.AT_RECENT@@3702.treefile'
            t_aih = 'Viridiplantae--Streptophyta--Arabidopsis.AT_AIH@@3702.treefile'
            t_core = 'Viridiplantae--Streptophyta--Arabidopsis.AT_CORE@@3702.treefile'
            (workdir / 'treedir' / t_recent).write_text(
                '(Viridiplantae--Streptophyta--Arabidopsis.AT_RECENT@@3702:0.1,Bacteria--Bacillota--Bacillus.B1@@1423:0.2);\n',
                encoding='utf-8',
            )
            (workdir / 'treedir' / t_aih).write_text(
                '((Viridiplantae--Streptophyta--Arabidopsis.AT_AIH@@3702:0.1,Viridiplantae--Chlorophyta--Chlamydomonas.CR_AIH@@3055:0.15)99:0.2,'
                'Bacteria--Pseudomonadota--Escherichia.E1@@562:0.25,Bacteria--Bacillota--Bacillus.B2@@1423:0.3);\n',
                encoding='utf-8',
            )
            (workdir / 'treedir' / t_core).write_text(
                '((Viridiplantae--Streptophyta--Arabidopsis.AT_CORE@@3702:0.05,Viridiplantae--Chlorophyta--Chlamydomonas.CR_CORE@@3055:0.05)100:0.1,'
                'Fungi--Ascomycota--Saccharomyces.S1@@4932:0.12);\n',
                encoding='utf-8',
            )

            # Scope 1 HGT_final_info.txt initially has ONLY AT_RECENT
            header = ['#GeneName', 'Shortname', 'Role', 'DonorNode', 'AI(CHE)', 'hU(CHS)', 'hBL(CHBL)', 'DirectionEvidence']
            s1_row = [
                'Viridiplantae--Streptophyta--Arabidopsis.AT_RECENT@@3702',
                'AT_RECENT', 'asReceptor', 'Bacteria.Bacillota',
                '45.0(100.0)', '120.0(100.0)', '35.0(100.0)', 'NA',
            ]
            (workdir / 'HGT_final_info.txt').write_text(
                '\t'.join(header) + '\n' + '\t'.join(s1_row) + '\n',
                encoding='utf-8',
            )
            (workdir / 'HGTids.txt').write_text('AT_RECENT\n', encoding='utf-8')

            args = types.SimpleNamespace(
                workdir=str(workdir),
                db=str(db_root),
                id='3702,3055',
                ids=['3702', '3055'],
                fl='spA.faa,spB.faa',
                fls=['spA.faa', 'spB.faa'],
                gnm='',
                gff3=None,
                gtf=None,
                gff=None,
                th=1,
                pj=1,
                sst='mmseqs',
                tt=None,
                py=100,
                cs=50,
                sf=10,
                preset='M3',
                dual_scope='auto',
                optional=None,
                donor=None,
                cutoff=0.0,
                ignore='',
                root_method='mad',
                root_window=0.05,
                root_outgroup=None,
                gtdb_tip_taxa=None,
                timetree_dir=None,
                direction_outgroup_assist=True,
                direction_local_dtl=False,
                ssnode=2,
                asnode=2,
                outgroupsize=3,
                minimalReceptorNumber=1,
                minimalDonorNumber=2,
                minAI=10.0,
                minHU=25.0,
                minHBL=0.0,
                minCH=0.0,
                taxonresolution=2,
                flank_n=2,
                fat=False,
                nofilter=False,
                singleseq_mode=False,
                target_resolved='',
                orphan_ai_pseudocount=False,
                orphan_ai_max_eout=1e-10,
                orphan_ai_donor_domains='Bacteria,Archaea,Fungi,Viruses',
            )

            captured_cmds = []

            def fake_run(cmd):
                captured_cmds.append(list(cmd))
                # Verify Scope-2 passed `-opt Viridiplantae` and ONLY staged the non-CORE multi-species AIH tree!
                opt_idx = cmd.index('-opt')
                self.assertEqual(cmd[opt_idx + 1], 'Viridiplantae')
                fp_dir = Path(cmd[cmd.index('-fp') + 1])
                staged_trees = sorted(os.listdir(fp_dir / 'treedir'))
                self.assertEqual(staged_trees, [t_aih])

                # Emit Scope-2 output containing AT_AIH, CR_AIH, duplicate AT_RECENT, and a hypothetical rogue AT_CORE
                # to verify merge_scope1_and_scope2_tables deduplicates AT_RECENT and strictly blocks AT_CORE!
                ev_rel = 'HGT_direction/aih_ev.json'
                (fp_dir / 'HGT_direction').mkdir(parents=True, exist_ok=True)
                (fp_dir / ev_rel).write_text('{"role":"asReceptor"}\n', encoding='utf-8')
                s2_lines = [
                    '\t'.join(header),
                    '\t'.join([
                        'Viridiplantae--Streptophyta--Arabidopsis.AT_AIH@@3702',
                        'AT_AIH', 'asReceptor', 'Bacteria.Pseudomonadota',
                        '88.5(100.0)', '210.0(100.0)', '42.0(100.0)', ev_rel,
                    ]),
                    '\t'.join([
                        'Viridiplantae--Chlorophyta--Chlamydomonas.CR_AIH@@3055',
                        'CR_AIH', 'asReceptor', 'Bacteria.Pseudomonadota',
                        '64.2(100.0)', '155.0(100.0)', '31.0(100.0)', ev_rel,
                    ]),
                    '\t'.join([
                        'Viridiplantae--Streptophyta--Arabidopsis.AT_RECENT@@3702',
                        'AT_RECENT', 'asReceptor', 'SHOULD_NOT_OVERWRITE_SCOPE1',
                        '10.0(50.0)', '25.0(50.0)', '1.0(50.0)', 'NA',
                    ]),
                    '\t'.join([
                        'Viridiplantae--Streptophyta--Arabidopsis.AT_CORE@@3702',
                        'AT_CORE', 'asReceptor', 'ROGUE_CORE_MUST_BE_BLOCKED',
                        '99.0(100.0)', '250.0(100.0)', '50.0(100.0)', 'NA',
                    ]),
                ]
                (fp_dir / 'HGT_final_info.txt').write_text('\n'.join(s2_lines) + '\n', encoding='utf-8')

            with mock.patch.object(cs, 'run', side_effect=fake_run):
                summary = dual_scope.run_cohort_lca_scope2(args)

            self.assertEqual(len(captured_cmds), 1)
            self.assertIsNotNone(summary)
            self.assertEqual(summary['cohort_lca_name'], 'Viridiplantae')
            self.assertEqual(summary['cohort_lca_taxid'], 33090)
            self.assertEqual(summary['candidate_multi_species_trees'], 1)
            self.assertEqual(summary['scope1_retained'], 1)
            self.assertEqual(summary['scope2_added'], 2)
            self.assertEqual(summary['total_retained'], 3)

            # Verify merged HGT_final_info.txt & HGTids.txt & relocated DirectionEvidence
            _, final_rows = dual_scope._read_tsv_header_and_rows(str(workdir / 'HGT_final_info.txt'))
            self.assertEqual([r[1] for r in final_rows], ['AT_RECENT', 'AT_AIH', 'CR_AIH'])
            # Scope-1 AT_RECENT row preserved verbatim
            self.assertEqual(final_rows[0][3], 'Bacteria.Bacillota')
            # Scope-2 DirectionEvidence relocated cleanly under reportdir/dual_scope_lca/
            self.assertEqual(final_rows[1][7], 'reportdir/dual_scope_lca/HGT_direction/aih_ev.json')
            self.assertTrue((workdir / final_rows[1][7]).is_file())
            # HGTids.txt updated and 0 CORE overlap
            hgt_ids = set((workdir / 'HGTids.txt').read_text(encoding='utf-8').splitlines())
            self.assertEqual(hgt_ids, {'AT_RECENT', 'AT_AIH', 'CR_AIH'})
            self.assertNotIn('AT_CORE', hgt_ids)
            self.assertNotIn('CR_CORE', hgt_ids)

            # Verify singlegenome (N=1) is a strict no-op returning None
            single_args = copy.copy(args) if hasattr(args, '__copy__') else types.SimpleNamespace(**vars(args))
            single_args.id = '224129'
            single_args.ids = ['224129']
            if hasattr(single_args, '_cached_cohort_lca'):
                delattr(single_args, '_cached_cohort_lca')
            with mock.patch.object(cs, 'run') as m_single:
                res_single = dual_scope.run_cohort_lca_scope2(single_args)
                self.assertIsNone(res_single)
                m_single.assert_not_called()

    def test_5_live_cli_help_includes_preset_across_all_entrypoints(self):
        """All live CLI entrypoints (-h / --help) exit 0 and advertise -preset and -dual-scope."""
        import subprocess
        entrypoints = [
            [sys.executable, str(ROOT / 'hgtstart'), '-h'],
            [sys.executable, str(ROOT / 'hgtstart'), '-mode', 'singleseq', '-h'],
            [sys.executable, str(ROOT / 'hgtstart'), '-mode', 'multiseqs', '-h'],
            [sys.executable, str(ROOT / 'hgtstart'), '-mode', 'singlegenome', '-h'],
            [sys.executable, str(ROOT / 'hgtstart'), '-mode', 'multigenomes', '-h'],
            [sys.executable, str(ROOT / 'blocks' / 'inferHGT'), '-h'],
        ]
        for cmd in entrypoints:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
            self.assertEqual(
                proc.returncode, 0,
                f"CLI help failed for {' '.join(cmd)}:\nSTDERR:\n{proc.stderr}",
            )
            self.assertIn('-preset', proc.stdout, f"Missing -preset in {' '.join(cmd)}")
            self.assertIn('-dual-scope', proc.stdout, f"Missing -dual-scope in {' '.join(cmd)}")


if __name__ == '__main__':
    unittest.main()
