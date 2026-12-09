#!/usr/bin/env python3
"""Unit tests for Step-0 CORE early bypass under `-prefilter on` in HGTstart v1.0.0.

Verifies:
  1. Species-isolated Step-0 `COREids.txt` -> `NID` resolution across single-species,
     multi-species, duplicate-stem assemblies, and `FLANKING` exclusion.
  2. `-prefilter on` skips pure Step-0 `CORE` queries before Pfam/VOG `hmmscan`, EX/VOG
     batch homology search, `buildhog` pool extraction, MSA, and ML tree building,
     records `core_skipped` telemetry, and preserves `COREids.txt` byte-for-byte;
     `-prefilter off` preserves 100% unmasked `CORE` alignment and tree building.
  3. Multi-species (`multigenomes`) mixed `CORE` + non-`CORE` HOGs retain 100% of
     non-`CORE` queries (both multi-unit orthology-split HOGs and mixed single-subgroup
     clusters) while bypassing pure-`CORE` cross-species HOGs and pure-`CORE` units.
  4. Subgroup-level `CORE` bypass inside `round1_pool` and incremental retuning
     (`-prefilter on` threshold retune -> `-prefilter off` -> `-prefilter on`).
"""
from argparse import Namespace
import contextlib
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))

import caller_steps as cs
import early_prefilter
import family_flow as flow
import family_id_store as fis
import query_orthology
import round1_pool


class TestPrefilterCoreBypass(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_1_load_step0_core_nids_species_isolation_and_flanking_exclusion(self):
        # 1a. Single-species: TARGET CORE matched, FLANKING ignored even if listed in COREids.txt
        prep_single = self.base / 'prep_single'
        prep_single.mkdir()
        (prep_single / 'COREids.txt').write_text('# comment\ncore_1\nflank_core\n')
        faa = str(self.base / 'sp.faa')
        rows_single = [
            ['n__0@@3702', 'Viridiplantae--Streptophyta--Arabidopsis.core_1@@3702', 'core_1', faa, 'core_1', 'SINGLEGENOME', 'HOG:1', 'NA', 'NA', 'TARGET'],
            ['n__1@@3702', 'Viridiplantae--Streptophyta--Arabidopsis.hgt_1@@3702', 'hgt_1', faa, 'hgt_1', 'SINGLEGENOME', 'HOG:2', 'NA', 'NA', 'TARGET'],
            ['n__2@@3702', 'Viridiplantae--Streptophyta--Arabidopsis.flank_core@@3702', 'flank_core', faa, 'flank_core', 'SINGLESEQ', 'HOG:3', 'NA', 'NA', 'FLANKING'],
        ]
        nids_single = cs.load_step0_core_nids(prep_single, rows_single)
        self.assertEqual(nids_single, frozenset({'n__0@@3702'}))

        # 1b. Multi-species with duplicate filename stems (GCF_A/proteins.faa vs GCF_B/proteins.faa)
        # Same short gene ID `g1` is CORE in GCF_A ONLY and non-CORE in GCF_B!
        prep_multi = self.base / 'prep_multi'
        fl_a = self.base / 'GCF_A/proteins.faa'
        fl_b = self.base / 'GCF_B/proteins.faa'
        fl_a.parent.mkdir(parents=True)
        fl_b.parent.mkdir(parents=True)
        fl_a.write_text('>g1\nMKKLLVLGAVLL\n')
        fl_b.write_text('>g1\nMKKLLVLGAVLL\n')
        fls = [str(fl_a), str(fl_b)]
        stems = cs.resolve_fl_stems(fls)
        (prep_multi / (stems[0] + '_dir')).mkdir(parents=True)
        (prep_multi / (stems[1] + '_dir')).mkdir(parents=True)
        (prep_multi / (stems[0] + '_dir') / 'COREids.txt').write_text('g1\n')
        (prep_multi / (stems[1] + '_dir') / 'COREids.txt').write_text('other_core_b\n')
        rows_multi = [
            ['n__0@@100', 'Bacteria--P--SpA.g1@@100', 'g1', str(fl_a), 'g1', 'MULTIGENOMES', 'HOG:10', 'NA', 'NA', 'TARGET'],
            ['n__1@@200', 'Bacteria--P--SpB.g1@@200', 'g1', str(fl_b), 'g1', 'MULTIGENOMES', 'HOG:10', 'NA', 'NA', 'TARGET'],
        ]
        nids_multi = cs.load_step0_core_nids(prep_multi, rows_multi, fls=fls, multi=True)
        self.assertEqual(nids_multi, frozenset({'n__0@@100'}))

    def test_2_singlegenome_prefilter_on_vs_off_core_bypass_and_telemetry(self):
        def _run_fixture(prefilter_mode):
            wroot = self.base / f'sg_{prefilter_mode}'
            state = wroot / '.hgtstart6'
            prep = state / 'prepared'
            (prep / 'filesdir').mkdir(parents=True)
            faa = self.base / f'host_{prefilter_mode}.faa'
            seq = 'M' + ('ACDEFGHIKLMNPQRSTVWY' * 3)
            faa.write_text(f'>core_alpha\n{seq}\n>core_beta\n{seq}\n>cand_hgt\n{seq}\n')
            core_bytes = b'core_alpha\ncore_beta\n'
            (prep / 'COREids.txt').write_bytes(core_bytes)

            qid_rows = [
                ['n__0@@3702', 'Eukaryota--Streptophyta--Arabidopsis.core_alpha@@3702', 'core_alpha', str(faa), 'core_alpha', 'SINGLEGENOME', 'HOG:0', 'NA', 'NA', 'TARGET'],
                ['n__1@@3702', 'Eukaryota--Streptophyta--Arabidopsis.core_beta@@3702', 'core_beta', str(faa), 'core_beta', 'SINGLEGENOME', 'HOG:1', 'NA', 'NA', 'TARGET'],
                ['n__2@@3702', 'Eukaryota--Streptophyta--Arabidopsis.cand_hgt@@3702', 'cand_hgt', str(faa), 'cand_hgt', 'SINGLEGENOME', 'HOG:2', 'NA', 'NA', 'TARGET'],
            ]
            cs.write_qid(str(prep / 'Query_sequences_id.txt'), qid_rows)
            for r in qid_rows:
                (prep / 'filesdir' / r[0]).write_text(f'>{r[0]} {r[2]}\n{seq}\n')

            db = self.base / f'db_{prefilter_mode}'
            (db / 'routinedatabase/pfam').mkdir(parents=True)
            (db / 'routinedatabase/pfam/Pfam.hmm').write_text('HMM\n')
            (db / 'exclude/subdb').mkdir(parents=True)
            (db / 'exclude/subdb/subdb_list.txt').write_text('Bacteria--Pseudomonadota\t10\n')

            families = [('HOG:0', ['n__0@@3702']), ('HOG:1', ['n__1@@3702']), ('HOG:2', ['n__2@@3702'])]
            args = Namespace(
                fl=str(faa), db=str(db), id='3702', prefilter=prefilter_mode,
                pfhu=30.0, pfai=10.0, pfchs=80.0, pfrank='superkingdom', pfminrank=None,
                pft='0', pfskip=-1, pdelta=0.0, pdelta_n=3, sst='diamond', clust='hog',
                th=1, pj=1, case=1, case_id=0, step='1', resume=False, force=False, quiet=True,
                max_active_cases=1, node_scratch=False, prefilter_only=False, trees_from_off=None,
                workdir=str(wroot), mode_tag='singlegenome', savestoragespace=False, finalize=False,
                root_method='mad', root_window=0.05, root_outgroup=None, taxonresolution=3,
                target=None, singleseq_mode=False, pfam_db=None,
            )
            manifest = wroot / 'case_commands/manifest.json'
            data = {
                'schema': 6,
                'representative_scans': True,
                'representative_round1': True,
                'config': flow.config(args, 'singlegenome'),
                'families': families,
                'cases': [[0, 1, 2]],
                'requested': 1,
                'case_n': 1,
                'max_active_cases': 1,
                'node_scratch': False,
            }
            flow.write_commands(args, data, manifest, 'singlegenome')
            flow.atomic(flow.receipt(wroot, 0), 'DONE\n')

            scanned_headers = []
            ex_queries_seen = []
            buildhog_gids = []
            buildtree_reps = []

            def _fake_hmmscan_run(cmd, **kw):
                if '--tblout' in cmd:
                    q_p = Path(cmd[-1])
                    scanned_headers.extend(
                        ln[1:].split()[0] for ln in q_p.read_text().splitlines() if ln.startswith('>')
                    )
                    Path(cmd[cmd.index('--tblout') + 1]).write_text('')
                return 0

            def _fake_ex_prepare(s_args, q_groups, idx_list, *rest, **kw):
                for q, _, _ in q_groups:
                    ex_queries_seen.append(q)
                bdir = Path(s_args.workdir) / 'mock_ex_batch'
                bdir.mkdir(parents=True, exist_ok=True)
                return {i: (str(bdir), f'tok_{i}') for i in idx_list}

            def _fake_build_source_group(p_args, grps, g_dir, g_idx, batch_ok=True):
                buildhog_gids.append(grps[0][0])
                g0 = Path(g_dir) / 'g0'
                g0.mkdir(parents=True, exist_ok=True)
                (g0 / 'search_db.faa').write_text('>n_db_1@@562\n' + seq + '\n')
                (g0 / 'Database_sequences_id.txt').write_text('n_db_1@@562\tBacteria--Pseudomonadota--Escherichia_coli\thyp\tHOG:2\n')
                (g0 / 'subdb').mkdir(exist_ok=True)
                (g0 / 'subdb/subdb_list.txt').write_text('Bacteria--Pseudomonadota\t1\n')

            def _fake_round1_prepare(p_args, grps, g_list, r1_out):
                g0_r2 = Path(p_args.workdir) / 'groups/g0/round2'
                g0_r2.mkdir(parents=True, exist_ok=True)
                (g0_r2 / 'round2.faa').write_text('>n_db_1@@562\n' + seq + '\n')
                (g0_r2 / 'round2.faa.dmnd').write_text('DMND')
                (g0_r2 / 'all-bucket-hits.json').write_text('{"all_bucket_hits": true}\n')
                if str(getattr(p_args, 'prefilter', 'off')).lower() == 'on':
                    rep = grps[0][1][0]
                    gate = {
                        'policy': early_prefilter.POLICY,
                        'query': rep,
                        'decision': 'pass',
                        'reason': 'thresholds_met',
                        'all_bucket_hits': True,
                        'subjects': 5,
                        'levels': [],
                    }
                    (g0_r2 / 'early-gates.json').write_text(json.dumps({rep: gate}))
                return {0: str(g0_r2 / 'round2.faa.dmnd')}

            def _fake_step2_buildtree(b_args):
                w = Path(b_args.workdir)
                q_rows = cs.read_qid(b_args.qid_file)
                for s_i, r in enumerate(q_rows):
                    nid, defn = r[0], r[1]
                    buildtree_reps.append(nid)
                    (w / 'treedir').mkdir(exist_ok=True)
                    tf = w / 'treedir' / f'{defn}.treefile'
                    tf.write_text(f'({defn}:0.1,Bacteria--Pseudomonadota--Escherichia_coli.n_db_1@@562:0.2);\n')
                    mg = w / 'filesdir' / f'{nid}_2refseq_merged'
                    mg.write_text('>n_db_1@@562\n Score = 120 bits (1),  Expect = 1e-35,\n')
                    outs = [
                        {'member': nid, 'source_query': nid, 'source': mg.name, 'path': f'filesdir/{mg.name}', 'sha256': flow.digest(mg)},
                        {'member': nid, 'source_query': nid, 'source': tf.name, 'path': f'treedir/{tf.name}', 'sha256': flow.digest(tf)},
                    ]
                    pf_p = w / 'filesdir' / f'{nid}.prefilter.json'
                    if str(getattr(b_args, 'prefilter', 'off')).lower() == 'on':
                        early_prefilter.write(pf_p, {
                            'policy': early_prefilter.POLICY, 'query': nid, 'decision': 'pass',
                            'reason': 'thresholds_met', 'all_bucket_hits': True, 'subjects': 5, 'levels': [],
                        })
                    proj = {
                        'schema': 1, 'gid': s_i, 'representative': nid,
                        'tree_available': True, 'search_only': False, 'search_evidence_mode': 'round2_merged',
                        'members': [nid], 'outputs': outs,
                    }
                    (w / 'filesdir/member_projections').mkdir(parents=True, exist_ok=True)
                    (w / f'filesdir/member_projections/g{s_i}.json').write_text(json.dumps(proj))

            import ex_step2
            out_buf = io.StringIO()
            with patch.object(flow.cs, 'find_tool', return_value='hmmscan'), \
                 patch.object(flow.cs, 'run', side_effect=_fake_hmmscan_run), \
                 patch.object(ex_step2, 'prepare', side_effect=_fake_ex_prepare), \
                 patch.object(flow.cs, 'build_source_group', side_effect=_fake_build_source_group), \
                 patch.object(round1_pool, 'prepare', side_effect=_fake_round1_prepare), \
                 patch.object(flow.cs, 'step2_buildtree', side_effect=_fake_step2_buildtree), \
                 patch.object(flow.cs, 'write_step_complete_summary'), \
                 contextlib.redirect_stdout(out_buf):
                flow.run.__wrapped__(args, 'singlegenome', lambda _: None)
                dest = state / 'global'
                flow._prepare_global_dest(args, state, flow.load(manifest), dest)

            return {
                'wroot': wroot,
                'state': state,
                'dest': dest,
                'core_bytes': core_bytes,
                'scanned_headers': scanned_headers,
                'ex_queries_seen': ex_queries_seen,
                'buildhog_gids': buildhog_gids,
                'buildtree_reps': buildtree_reps,
                'stdout': out_buf.getvalue(),
            }

        # Run A: -prefilter on -> pure CORE queries bypass hmmscan, EX batch, buildhog, round1_pool, and buildtree!
        on_res = _run_fixture('on')
        self.assertEqual(on_res['scanned_headers'], ['n__2@@3702'])
        self.assertEqual(on_res['ex_queries_seen'], ['n__2@@3702'])
        self.assertEqual(on_res['buildhog_gids'], ['HOG:2'])
        self.assertEqual(on_res['buildtree_reps'], ['n__2@@3702'])
        self.assertIn('bypassing 2 Step-0 CORE queries', on_res['stdout'])
        self.assertIn('core_skipped=2', on_res['stdout'])

        for core_nid in ('n__0@@3702', 'n__1@@3702'):
            pf_rec = json.loads((on_res['dest'] / 'filesdir' / f'{core_nid}.prefilter.json').read_text())
            self.assertEqual(pf_rec['decision'], 'reject')
            self.assertEqual(pf_rec['reason'], 'step0_core_bypass')
            self.assertTrue(pf_rec['core_bypass'])
        treefiles_on = sorted(p.name for p in (on_res['dest'] / 'treedir').glob('*.treefile'))
        self.assertEqual(len(treefiles_on), 1)
        self.assertIn('cand_hgt', treefiles_on[0])

        # Telemetry JSON exists at both <workdir>/prefilter_summary.json and <dest>/prefilter/prefilter_summary.json
        for sum_p in (
            on_res['wroot'] / 'prefilter_summary.json',
            on_res['dest'] / 'prefilter/prefilter_summary.json',
            on_res['dest'] / 'prefilter/shared.HGT_prefilter_summary.json',
        ):
            self.assertTrue(sum_p.is_file(), str(sum_p))
            summary = json.loads(sum_p.read_text())
            self.assertEqual(summary['core_skipped'], 2)
            self.assertEqual(summary['core_skipped_representatives'], 2)
            self.assertEqual(summary['passed'], 1)
            self.assertEqual(summary['total_representatives'], 3)

        # Step-0 COREids.txt stays 100% byte-for-byte intact in prepared/ and global dest/
        self.assertEqual((on_res['state'] / 'prepared/COREids.txt').read_bytes(), on_res['core_bytes'])
        self.assertEqual((on_res['dest'] / 'COREids.txt').read_bytes(), on_res['core_bytes'])

        # Run B: -prefilter off -> 0 CORE genes skipped upfront (all 3 queries scanned & built!)
        off_res = _run_fixture('off')
        self.assertEqual(off_res['scanned_headers'], ['n__0@@3702', 'n__1@@3702', 'n__2@@3702'])
        self.assertEqual(off_res['buildhog_gids'], ['HOG:0', 'HOG:1', 'HOG:2'])
        self.assertEqual(off_res['buildtree_reps'], ['n__0@@3702', 'n__1@@3702', 'n__2@@3702'])
        self.assertEqual(len(list((off_res['dest'] / 'treedir').glob('*.treefile'))), 3)
        self.assertFalse((off_res['wroot'] / 'prefilter_summary.json').exists())

    def test_3_multigenomes_mixed_hogs_preserve_non_core_queries_and_shared_id_base(self):
        wroot = self.base / 'mg_mixed'
        state = wroot / '.hgtstart6'
        prep = state / 'prepared'
        (prep / 'filesdir').mkdir(parents=True)

        seq = 'M' + ('ACDEFGHIKLMNPQRSTVWY' * 3)
        fl_a = self.base / 'spA.faa'
        fl_b = self.base / 'spB.faa'
        fl_a.write_text(f'>a_core0\n{seq}\n>a_core1\n{seq}\n>a_xeno1\n{seq}\n>a_core2\n{seq}\n')
        fl_b.write_text(f'>b_core0\n{seq}\n>b_core1\n{seq}\n>b_noncore2\n{seq}\n')
        (prep / 'spA_dir').mkdir(parents=True)
        (prep / 'spB_dir').mkdir(parents=True)
        (prep / 'spA_dir/COREids.txt').write_text('a_core0\na_core1\na_core2\n')
        (prep / 'spB_dir/COREids.txt').write_text('b_core0\nb_core1\n')

        # HOG:0 = [a_core0, b_core0] -> 100% CORE across both species (must bypass REvolutionH-tl + search + tree!)
        # HOG:1 = [a_core1, b_core1, a_xeno1] -> Mixed multi-unit HOG:
        #         Unit 0 = [a_core1, b_core1] (100% CORE -> bypass unit 0 without seeding empty shared_id_base.gz!)
        #         Unit 1 = [a_xeno1] (non-CORE xenolog -> MUST build tree & seed shared_id_base.gz!)
        # HOG:2 = [a_core2, b_noncore2] -> Mixed single-subgroup cluster `(a_core2, [a_core2, b_noncore2])`:
        #         Even though rep `a_core2` is CORE, `b_noncore2` is non-CORE, so subgroup MUST NOT be skipped!
        qid_rows = [
            ['n__0@@101', 'Eukaryota--Chlorophyta--SpA.a_core0@@101', 'a_core0', str(fl_a), 'a_core0', 'MULTIGENOMES', 'HOG:0', 'NA', 'NA', 'TARGET'],
            ['n__1@@102', 'Eukaryota--Chlorophyta--SpB.b_core0@@102', 'b_core0', str(fl_b), 'b_core0', 'MULTIGENOMES', 'HOG:0', 'NA', 'NA', 'TARGET'],
            ['n__2@@101', 'Eukaryota--Chlorophyta--SpA.a_core1@@101', 'a_core1', str(fl_a), 'a_core1', 'MULTIGENOMES', 'HOG:1', 'NA', 'NA', 'TARGET'],
            ['n__3@@102', 'Eukaryota--Chlorophyta--SpB.b_core1@@102', 'b_core1', str(fl_b), 'b_core1', 'MULTIGENOMES', 'HOG:1', 'NA', 'NA', 'TARGET'],
            ['n__4@@101', 'Eukaryota--Chlorophyta--SpA.a_xeno1@@101', 'a_xeno1', str(fl_a), 'a_xeno1', 'MULTIGENOMES', 'HOG:1', 'NA', 'NA', 'TARGET'],
            ['n__5@@101', 'Eukaryota--Chlorophyta--SpA.a_core2@@101', 'a_core2', str(fl_a), 'a_core2', 'MULTIGENOMES', 'HOG:2', 'NA', 'NA', 'TARGET'],
            ['n__6@@102', 'Eukaryota--Chlorophyta--SpB.b_noncore2@@102', 'b_noncore2', str(fl_b), 'b_noncore2', 'MULTIGENOMES', 'HOG:2', 'NA', 'NA', 'TARGET'],
        ]
        cs.write_qid(str(prep / 'Query_sequences_id.txt'), qid_rows)
        for r in qid_rows:
            (prep / 'filesdir' / r[0]).write_text(f'>{r[0]} {r[2]}\n{seq}\n')

        families = [
            ('HOG:0', ['n__0@@101', 'n__1@@102']),
            ('HOG:1', ['n__2@@101', 'n__3@@102', 'n__4@@101']),
            ('HOG:2', ['n__5@@101', 'n__6@@102']),
        ]
        db = self.base / 'db_mg'
        (db / 'routinedatabase/pfam').mkdir(parents=True)
        (db / 'routinedatabase/pfam/Pfam.hmm').write_text('HMM\n')

        args = Namespace(
            fl=f'{fl_a},{fl_b}', fls=[str(fl_a), str(fl_b)], ids=['101', '102'],
            gnm='', gnms=[], gff='', gffs=[], gff3='', gtf='', gff_flag=None,
            db=str(db), id='101,102', prefilter='on',
            pfhu=30.0, pfai=10.0, pfchs=80.0, pfrank='superkingdom', pfminrank='phylum',
            pft='0', pfskip=-1, pdelta=0.0, pdelta_n=3, sst='mmseqs', clust='hog+revolutionhtl',
            th=1, pj=1, case=1, case_id=0, step='1', resume=False, force=False, quiet=True,
            max_active_cases=1, node_scratch=False, prefilter_only=False, trees_from_off=None,
            workdir=str(wroot), mode_tag='multigenomes', savestoragespace=False, finalize=False,
            root_method='mad', root_window=0.05, root_outgroup=None, taxonresolution=3,
            target=None, singleseq_mode=False, pfam_db=None,
        )
        manifest = wroot / 'case_commands/manifest.json'
        policy = {'method': 'mmseqs-joint-v1', 'identity': 0.90, 'coverage': 0.95, 'max_tips': 2}
        data = {
            'schema': 6,
            'representative_scans': True,
            'representative_round1': True,
            'config': flow.config(args, 'multigenomes'),
            'families': families,
            'cases': [[0, 1, 2]],
            'requested': 1,
            'case_n': 1,
            'max_active_cases': 1,
            'node_scratch': False,
            'query_orthology': {
                'query_residues': len(seq) * 7,
                'engine': 'REvolutionH-tl',
                'version': query_orthology.VERSION,
                'domain_search': 'hmmscan-tree-representatives',
                'representative_policy': policy,
            },
        }
        flow.write_commands(args, data, manifest, 'multigenomes')
        flow.atomic(flow.receipt(wroot, 0), 'DONE\n')

        bmg_pending_seen = []
        built_reps = []

        def _fake_bmg_run(cmd, **kw):
            in_json = Path(cmd[-1])
            payload = json.loads(in_json.read_text())
            bmg_pending_seen.extend(sorted(payload['families'].keys()))
            out_folder = in_json.parent
            # GID 1: split into Unit 0 (pure CORE) and Unit 1 (non-CORE a_xeno1)
            if '1' in payload['families']:
                (out_folder / '1.json').write_text(json.dumps({
                    'status': 'inferred',
                    'inferred': ['n__2@@101', 'n__3@@102', 'n__4@@101'],
                    'groups': [['n__2@@101', 'n__3@@102'], ['n__4@@101']],
                    'orthology_groups': [['n__2@@101', 'n__3@@102'], ['n__4@@101']],
                    'tree': '(n__2@@101,n__3@@102,n__4@@101);',
                }))
            # GID 2: single mixed 90% subgroup [n__5@@101, n__6@@102] with CORE rep n__5@@101!
            if '2' in payload['families']:
                (out_folder / '2.json').write_text(json.dumps({
                    'status': 'inferred',
                    'inferred': ['n__5@@101', 'n__6@@102'],
                    'groups': [['n__5@@101', 'n__6@@102']],
                    'orthology_groups': [['n__5@@101', 'n__6@@102']],
                    'tree': '(n__5@@101,n__6@@102);',
                }))
            return Namespace(returncode=0)

        def _fake_runtime_load(_pkg):
            return None, {'BUSCO Python': sys.executable, 'mmseqs': 'mmseqs', 'diamond': 'diamond'}

        def _fake_build_source_group(p_args, grps, g_dir, g_idx, batch_ok=True):
            g0 = Path(g_dir) / 'g0'
            g0.mkdir(parents=True, exist_ok=True)
            db_txt = ''.join(
                f'n_ref_{k}@@562\tBacteria--Pseudomonadota--Sp_{k}\thyp\t{grps[0][0]}\n'
                for k in range(20)
            )
            (g0 / 'search_db.faa').write_text('>n_ref_0@@562\n' + seq + '\n')
            (g0 / 'Database_sequences_id.txt').write_text(db_txt)
            (g0 / 'subdb').mkdir(exist_ok=True)
            (g0 / 'subdb/subdb_list.txt').write_text('Bacteria--Pseudomonadota\t20\n')

        def _fake_round1_prepare(p_args, grps, g_list, r1_out):
            g0_r2 = Path(p_args.workdir) / 'groups/g0/round2'
            g0_r2.mkdir(parents=True, exist_ok=True)
            (g0_r2 / 'round2.faa').write_text('>n_ref_0@@562\n' + seq + '\n')
            (g0_r2 / 'round2.faa.dmnd').write_text('DMND')
            (g0_r2 / 'all-bucket-hits.json').write_text('{"all_bucket_hits": true}\n')
            rep = grps[0][1][0]
            (g0_r2 / 'early-gates.json').write_text(json.dumps({
                rep: {'policy': early_prefilter.POLICY, 'query': rep, 'decision': 'pass',
                      'reason': 'thresholds_met', 'all_bucket_hits': True, 'subjects': 20, 'levels': []}
            }))
            return {0: str(g0_r2 / 'round2.faa.dmnd')}

        def _fake_step2_buildtree(b_args):
            w = Path(b_args.workdir)
            q_map = {r[0]: r for r in cs.read_qid(b_args.qid_file)}
            subgroups, _ = cs.read_groups_tsv(b_args.groups_tsv)
            for s_i, (rep, sub_m, _) in enumerate(subgroups):
                built_reps.append(rep)
                (w / 'treedir').mkdir(exist_ok=True)
                outs = []
                for m in sub_m:
                    defn = q_map[m][1]
                    tf = w / 'treedir' / f'{defn}.treefile'
                    tf.write_text(f'({defn}:0.1,Bacteria--Pseudomonadota--Sp_0.n_ref_0@@562:0.2);\n')
                    mg = w / 'filesdir' / f'{m}_2refseq_merged'
                    mg.write_text('>n_ref_0@@562\n Score = 140 bits (1),  Expect = 1e-45,\n')
                    outs.append({'member': m, 'source_query': rep, 'source': mg.name, 'path': f'filesdir/{mg.name}', 'sha256': flow.digest(mg)})
                    outs.append({'member': m, 'source_query': rep, 'source': tf.name, 'path': f'treedir/{tf.name}', 'sha256': flow.digest(tf)})
                pf_p = w / 'filesdir' / f'{rep}.prefilter.json'
                early_prefilter.write(pf_p, {
                    'policy': early_prefilter.POLICY, 'query': rep, 'decision': 'pass',
                    'reason': 'thresholds_met', 'all_bucket_hits': True, 'subjects': 20, 'levels': [],
                })
                proj = {
                    'schema': 1, 'gid': s_i, 'representative': rep,
                    'tree_available': True, 'search_only': False, 'search_evidence_mode': 'round2_merged',
                    'members': list(sub_m), 'outputs': outs,
                }
                (w / 'filesdir/member_projections').mkdir(parents=True, exist_ok=True)
                (w / f'filesdir/member_projections/g{s_i}.json').write_text(json.dumps(proj))

        with patch.object(query_orthology.runtime_bootstrap, 'load', side_effect=_fake_runtime_load), \
             patch.object(query_orthology.subprocess, 'run', side_effect=_fake_bmg_run), \
             patch.object(flow.cs, 'find_tool', return_value='hmmscan'), \
             patch.object(flow.cs, 'run', side_effect=lambda cmd, **kw: Path(cmd[cmd.index('--tblout') + 1]).write_text('') if '--tblout' in cmd else 0), \
             patch.object(flow.cs, 'build_source_group', side_effect=_fake_build_source_group), \
             patch.object(round1_pool, 'prepare', side_effect=_fake_round1_prepare), \
             patch.object(flow.cs, 'step2_buildtree', side_effect=_fake_step2_buildtree), \
             patch.object(flow.cs, 'write_step_complete_summary'), \
             contextlib.redirect_stdout(io.StringIO()):
            flow.run.__wrapped__(args, 'multigenomes', lambda _: None)
            dest = state / 'global'
            a_glob, _rows, qid_map, _multi, _merged = flow._prepare_global_dest(args, state, flow.load(manifest), dest)
            query_orthology.publish(state, flow.load(manifest), dest, qid_map)

        # Pure-CORE HOG:0 was skipped BEFORE REvolutionH-tl BMG; ONLY mixed HOGs 1 and 2 ran BMG!
        self.assertEqual(bmg_pending_seen, ['1', '2'])
        # Built representatives: n__4@@101 (HOG:1 Unit 1 xenolog) and n__5@@101 (HOG:2 mixed subgroup rep)
        self.assertEqual(built_reps, ['n__4@@101', 'n__5@@101'])

        # Non-CORE queries a_xeno1 AND b_noncore2 both produced trees in global treedir!
        built_trees = {p.name for p in (dest / 'treedir').glob('*.treefile')}
        self.assertIn('Eukaryota--Chlorophyta--SpA.a_xeno1@@101.treefile', built_trees)
        self.assertIn('Eukaryota--Chlorophyta--SpB.b_noncore2@@102.treefile', built_trees)
        self.assertNotIn('Eukaryota--Chlorophyta--SpA.a_core0@@101.treefile', built_trees)
        self.assertNotIn('Eukaryota--Chlorophyta--SpA.a_core1@@101.treefile', built_trees)

        # Verify bypassed Unit 0 of HOG:1 did NOT seed shared_id_base.gz with empty bytes!
        fam1_base_meta = json.loads((state / 'families/1' / fis.BASE_META_NAME).read_text())
        self.assertEqual(fam1_base_meta['lines'], 20)
        self.assertGreater(fam1_base_meta['bytes'], 100)

        # Summary telemetry: 2 bypassed pure-CORE subgroups ([a_core0,b_core0] + [a_core1,b_core1] = 4 CORE queries)
        summary = json.loads((wroot / 'prefilter_summary.json').read_text())
        self.assertEqual(summary['core_skipped'], 4)
        self.assertEqual(summary['core_skipped_representatives'], 2)
        self.assertEqual(summary['passed'], 2)

        # query_orthology/members.tsv published cleanly with step0_core_bypass provenance
        members_tsv = (dest / 'query_orthology/members.tsv').read_text()
        self.assertIn('step0_core_bypass', members_tsv)
        self.assertEqual((dest / 'spA_dir/COREids.txt').read_text(), 'a_core0\na_core1\na_core2\n')
        self.assertEqual((dest / 'spB_dir/COREids.txt').read_text(), 'b_core0\nb_core1\n')

    def test_4_subgroup_level_round1_bypass_and_bidirectional_retune(self):
        # 4a. Subgroup-level CORE bypass inside round1_pool.prepare (mixed single-unit family)
        work = self.base / 'r1_sub'
        (work / 'filesdir').mkdir(parents=True)
        (work / 'groups/g0').mkdir(parents=True)
        seq = 'M' + ('ACDEFGHIKLMNPQRSTVWY' * 3)
        for nid in ('n__0@@10', 'n__1@@10'):
            (work / 'filesdir' / nid).write_text(f'>{nid}\n{seq}\n')
        cs.write_qid(str(work / 'Query_sequences_id.txt'), [
            ['n__0@@10', 'Host.c0@@10', 'c0', 'a.faa', 'c0', 'SINGLEGENOME', 'HOG:0', 'n__0@@10', '0', 'TARGET'],
            ['n__1@@10', 'Host.h1@@10', 'h1', 'a.faa', 'h1', 'SINGLEGENOME', 'HOG:0', 'n__1@@10', '1', 'TARGET'],
        ])
        (work / 'groups/g0/groups.tsv').write_text('0\tn__0@@10\tn__0@@10\n1\tn__1@@10\tn__1@@10\n')
        (work / 'groups/g0/search_db.faa').write_text('>n_db_1@@562\n' + seq + '\n')
        (work / 'groups/g0/subdb').mkdir()
        (work / 'groups/g0/subdb/subdb_list.txt').write_text('Bacteria--Pseudomonadota\t1\n')

        r1_launched = []

        def _fake_r1_query(_py, _bt, _sargs, rep_fa, _scandb, _subdb, _exdb, _vog, _outdir, base_p, **kw):
            rep_id = os.path.basename(rep_fa)
            r1_launched.append(rep_id)
            Path(base_p + '.gate.json').write_text(json.dumps({
                'policy': early_prefilter.POLICY, 'query': rep_id, 'decision': 'pass',
                'reason': 'thresholds_met', 'all_bucket_hits': True, 'subjects': 1, 'levels': [],
            }))
            Path(base_p + '.round1.hmm.nids').write_text('n_db_1@@562\n')
            return True

        r1_args = Namespace(
            workdir=str(work), qid_file=str(work / 'Query_sequences_id.txt'),
            scandb_dir=str(work / 'groups'), db=str(self.base / 'empty_db'),
            prefilter='on', prefilter_only=False, representative_round1=True,
            all_bucket_hits=True, pfhu=30.0, pfai=10.0, pfchs=80.0,
            pfrank='superkingdom', pfminrank=None, pft='0', pfskip=-1,
            pdelta=0.0, pdelta_n=3, sst='diamond', th=1, round1_jobs=1,
            search_threads=1, case_ex_lookup={'n__1@@10': ('/tmp/b', 'tok1', 0)},
            core_bypass_reps={'n__0@@10'}, core_bypass_members={'n__0@@10': ['n__0@@10']},
            first_round_archive=None, force=False,
        )
        with patch.object(round1_pool, 'run_round1_query', side_effect=_fake_r1_query), \
             patch.object(round1_pool, 'build_round2', return_value=(True, str(work / 'groups/g0/round2/round2.faa.dmnd'))), \
             contextlib.redirect_stdout(io.StringIO()):
            round1_pool.prepare(r1_args, [('HOG:0', ['n__0@@10', 'n__1@@10'])], [0], str(work / '.round1'))

        # ONLY non-CORE subgroup rep n__1@@10 ran round1 search; CORE rep n__0@@10 got direct bypass receipt!
        self.assertEqual(r1_launched, ['n__1@@10'])
        early_gates = json.loads((work / 'groups/g0/round2/early-gates.json').read_text())
        self.assertEqual(early_gates['n__0@@10']['reason'], 'step0_core_bypass')
        self.assertEqual(early_gates['n__0@@10']['decision'], 'reject')
        self.assertEqual(early_gates['n__1@@10']['decision'], 'pass')

        # 4b. Incremental retuning: -prefilter on (-phu 60 -> -phu 0) -> -prefilter off -> -prefilter on
        rt_work = self.base / 'retune_core'
        state = rt_work / '.hgtstart6'
        prep = state / 'prepared'
        (prep / 'filesdir').mkdir(parents=True)
        faa = self.base / 'rt.faa'
        faa.write_text(f'>c_gene\n{seq}\n>h_gene\n{seq}\n')
        (prep / 'COREids.txt').write_text('c_gene\n')
        qid_rows = [
            ['n__0@@3702', 'Host.c_gene@@3702', 'c_gene', str(faa), 'c_gene', 'SINGLEGENOME', 'HOG:0', 'NA', 'NA', 'TARGET'],
            ['n__1@@3702', 'Host.h_gene@@3702', 'h_gene', str(faa), 'h_gene', 'SINGLEGENOME', 'HOG:1', 'NA', 'NA', 'TARGET'],
        ]
        cs.write_qid(str(prep / 'Query_sequences_id.txt'), qid_rows)
        for r in qid_rows:
            (prep / 'filesdir' / r[0]).write_text(f'>{r[0]}\n{seq}\n')

        families = [('HOG:0', ['n__0@@3702']), ('HOG:1', ['n__1@@3702'])]

        def _mk_rt_args(prefilter='on', pfhu=60.0):
            return Namespace(
                fl=str(faa), db=str(self.base / 'rt_db'), id='3702', prefilter=prefilter,
                pfhu=pfhu, pfai=10.0, pfchs=80.0, pfrank='superkingdom', pfminrank=None,
                pft='0', pfskip=-1, pdelta=0.0, pdelta_n=3, sst='mmseqs', clust='hog',
                th=1, pj=1, case=1, case_id=0, step='1', resume=True, force=False, quiet=True,
                max_active_cases=1, node_scratch=False, prefilter_only=False, trees_from_off=None,
                workdir=str(rt_work), mode_tag='singlegenome', savestoragespace=False, finalize=False,
                root_method='mad', root_window=0.05, root_outgroup=None,
            )

        manifest = rt_work / 'case_commands/manifest.json'
        a_init = _mk_rt_args('on', 60.0)
        flow.write_commands(a_init, {
            'schema': 6, 'representative_scans': True, 'representative_round1': True,
            'config': flow.config(a_init, 'singlegenome'), 'families': families,
            'cases': [[0, 1]], 'requested': 1, 'case_n': 1, 'max_active_cases': 1, 'node_scratch': False,
        }, manifest, 'singlegenome')
        flow.atomic(flow.receipt(rt_work, 0), 'DONE\n')

        built_gids = []
        real_family = flow.family

        def _hybrid_family(f_args, st, gid, grp, rws, scan_p, scr, stg, ortho=None, plan=None, dest=None, scan_members=None, **kw):
            eff_dest = dest or (st / 'families' / str(gid))
            if (eff_dest / 'outputs.json').is_file():
                return
            core_set = getattr(f_args, 'core_nids', None) or frozenset()
            if cs.prefilter_core_bypass_enabled(f_args) and flow._is_pure_core_members(grp[1], core_set):
                return real_family(f_args, st, gid, grp, rws, scan_p, scr, stg, ortho, plan, dest, scan_members, **kw)
            built_gids.append(gid)
            rep = grp[1][0]
            pf_on = str(getattr(f_args, 'prefilter', 'off')).lower() == 'on'
            (eff_dest / 'filesdir/member_projections').mkdir(parents=True, exist_ok=True)
            (eff_dest / 'groups').mkdir(parents=True, exist_ok=True)
            (eff_dest / 'groups/groups.tsv').write_text(f'0\t{rep}\t{rep}\t0\n')
            cs.write_qid(str(eff_dest / 'Query_sequences_id.txt'), [rws[rep]])
            (eff_dest / 'treedir').mkdir(exist_ok=True)
            tf = eff_dest / 'treedir' / f'g{gid}.treefile'
            tf.write_text(f'({rws[rep][1]}:0.1,Bacteria--Test--S{gid}@@2:0.2);\n')
            mg = eff_dest / 'filesdir' / f'{rep}_2refseq_merged'
            mg.write_text('>n_db\n Score = 95 bits (1),  Expect = 1e-25,\n')
            outs = [
                {'member': rep, 'source_query': rep, 'source': mg.name, 'path': f'filesdir/{mg.name}', 'sha256': flow.digest(mg)},
                {'member': rep, 'source_query': rep, 'source': tf.name, 'path': f'treedir/{tf.name}', 'sha256': flow.digest(tf)},
            ]
            pf_p = eff_dest / 'filesdir' / (rep + '.prefilter.json')
            out_list = [o['path'] for o in outs]
            if pf_on:
                rec = {
                    'policy': early_prefilter.POLICY, 'query': rep, 'all_bucket_hits': True,
                    'subjects': 10, 'decision': 'pass', 'reason': 'balanced_thresholds_met',
                    'levels': [{
                        'skip': '3702', 'ingroup': '33090', 'hU': 80.0, 'CHS': 'NA', 'winner': 'NA',
                        'AI_low': 'NA', 'AI_high': 'NA', 'passed': True,
                        'balanced': {'M_3': 3, 'DELTA_3': 25.0, 'IN_SPECIES': 5, 'OUT_SPECIES': 10, 'SPECIES_EVIDENCE': 'two_sided'},
                        'result': [rep, 'kingdom', 'Viridiplantae', '5', '10', '80.00', '40.0', '90.0'],
                        'annotation': [rep, 'kingdom', 'Viridiplantae', '80.00'],
                    }],
                }
                early_prefilter.apply_delta(rec, 3, f_args.pfhu, 0.0)
                early_prefilter.write(pf_p, rec)
                out_list.append(f'filesdir/{pf_p.name}')
            proj = {
                'schema': 1, 'gid': 0, 'representative': rep, 'tree_available': True,
                'search_only': False, 'search_evidence_mode': 'round2_merged',
                'members': [rep], 'outputs': outs,
            }
            (eff_dest / 'filesdir/member_projections/g0.json').write_text(json.dumps(proj))
            (eff_dest / 'outputs.json').write_text(json.dumps({'outputs': out_list, 'subgroups': 1}))

        with patch.object(flow, 'scan_case'), \
             patch.object(flow, 'ex_case', return_value=None), \
             patch.object(flow, 'vog_case', return_value=None), \
             patch.object(flow, 'family', side_effect=_hybrid_family), \
             patch.object(flow.cs, 'write_step_complete_summary'), \
             contextlib.redirect_stdout(io.StringIO()):
            # Step A: -prefilter on -phu 60 -> gid 0 bypassed via real _bypass_pure_core_scope; ONLY gid 1 built!
            flow.run.__wrapped__(_mk_rt_args('on', 60.0), 'singlegenome', lambda _: None)
            self.assertEqual(built_gids, [1])
            self.assertFalse((state / 'families/0/treedir/g0.treefile').exists())
            t1_mtime = (state / 'families/1/treedir/g1.treefile').stat().st_mtime_ns

            # Step B: Relax threshold -prefilter on -phu 0 --resume -> gid 0 STAYS bypassed (0 rebuilds!)
            built_gids.clear()
            flow.run.__wrapped__(_mk_rt_args('on', 0.0), 'singlegenome', lambda _: None)
            self.assertEqual(built_gids, [])
            self.assertFalse((state / 'families/0/treedir/g0.treefile').exists())

            # Step C: Switch to -prefilter off --resume -> ONLY gid 0 builds unmasked tree; gid 1 mtime untouched!
            built_gids.clear()
            flow.run.__wrapped__(_mk_rt_args('off', 0.0), 'singlegenome', lambda _: None)
            self.assertEqual(built_gids, [0])
            self.assertTrue((state / 'families/0/treedir/g0.treefile').is_file())
            self.assertEqual((state / 'families/1/treedir/g1.treefile').stat().st_mtime_ns, t1_mtime)

            # Step D: Switch back to -prefilter on --resume -> CORE gid 0 tightens back to step0_core_bypass in memory (0 rebuilds for CORE gid 0!)
            built_gids.clear()
            flow.run.__wrapped__(_mk_rt_args('on', 30.0), 'singlegenome', lambda _: None)
            self.assertNotIn(0, built_gids)
            pf0 = json.loads((state / 'families/0/filesdir/n__0@@3702.prefilter.json').read_text())
            self.assertEqual(pf0['reason'], 'step0_core_bypass')
            self.assertNotIn('treedir/g0.treefile', flow.load(state / 'families/0/outputs.json')['outputs'])

    def test_5_downstream_postprocess_inputs_intact_without_core_trees(self):
        import clean_deliverables
        sp_dir = self.base / 'sp_deliverable_dir'
        sp_dir.mkdir()
        faa = self.base / 'sp.faa'
        gff = self.base / 'sp.gff3'
        seq = 'M' + ('ACDEFGHIKLMNPQRSTVWY' * 3)
        faa.write_text(f'>core_1\n{seq}\n>core_2\n{seq}\n>hgt_1\n{seq}\n')
        gff.write_text(
            '##gff-version 3\n'
            'chr1\t.\tgene\t100\t400\t.\t+\t.\tID=g1\n'
            'chr1\t.\tmRNA\t100\t400\t.\t+\t.\tID=m1;Parent=g1\n'
            'chr1\t.\tCDS\t100\t400\t.\t+\t0\tID=c1;Parent=m1;protein_id=core_1\n'
            'chr1\t.\tgene\t600\t900\t.\t+\t.\tID=g2\n'
            'chr1\t.\tmRNA\t600\t900\t.\t+\t.\tID=m2;Parent=g2\n'
            'chr1\t.\tCDS\t600\t900\t.\t+\t0\tID=c2;Parent=m2;protein_id=core_2\n'
            'chr1\t.\tgene\t1200\t1500\t.\t+\t.\tID=g3\n'
            'chr1\t.\tmRNA\t1200\t1500\t.\t+\t.\tID=m3;Parent=g3\n'
            'chr1\t.\tCDS\t1200\t1500\t.\t+\t0\tID=c3;Parent=m3;protein_id=hgt_1\n'
        )
        # Only hgt_1 has a tree in treedir/; core_1 and core_2 bypassed exsearch & buildtree under -prefilter on
        (sp_dir / 'treedir').mkdir()
        (sp_dir / 'treedir/Host.hgt_1@@3702.treefile').write_text('(Host.hgt_1@@3702:0.1,Donor.d1@@562:0.2);\n')
        (sp_dir / 'HGTids.txt').write_text('hgt_1\n')
        (sp_dir / 'COREids.txt').write_text('core_1\ncore_2\n')
        (sp_dir / 'HGT_final_info.txt').write_text('#GeneName\tShortname\tRole\nHost.hgt_1@@3702\thgt_1\tasReceptorHGT\n')

        sp_args = Namespace(workdir=str(sp_dir), fl=str(faa), gff3=str(gff), gtf=None, gff=None)
        clean_deliverables.ensure_raw_inputs_for_postprocess(sp_args)
        self.assertEqual((sp_dir / 'COREids.txt').read_text().splitlines(), ['core_1', 'core_2'])
        self.assertEqual((sp_dir / 'HGTids.txt').read_text().splitlines(), ['hgt_1'])


if __name__ == '__main__':
    unittest.main(verbosity=2)
