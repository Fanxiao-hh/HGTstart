"""Regression unit tests for dev19.7-direction-s4a_20261125:
  1. Factor A (default S4a): local cls==4-free clean spine & multi-copy interleaving/loss
  2. Factor B: GTDB exact species-cluster tip mapping & missing/malformed input fallback
  3. Factor C: species-tree-supported external outgroup sensitivity & root-flip veto
  4. Factor D: TimeTree HTTP-200 semantic-error audit & bidirectional coexistence window veto
  5. Factor E (opt-in --direction-local-dtl): exact local DL vs DTL reconciliation & provenance tag
  6. Coordinator fix: caller_steps.per_species_args resets sp.case=0 / sp.case_id=0 for step4_codonusage
  7. Backward compatibility: legacy manifest.json without new direction options passes check_config
"""
from __future__ import annotations

import csv
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'lib'))

import caller_steps  # noqa: E402
import family_flow  # noqa: E402
from lib.direction_s4a import (  # noqa: E402
    LightweightTaxGraph,
    TimeWindowEvaluator,
    exact_dl_vs_dtl_reconcile,
    parse_timetree_boundary,
)
from lib.hgt_direction import append_direction_columns, assess_info_file  # noqa: E402

NODES_DMP = """1\t|\t1\t|\tno rank\t|
131567\t|\t1\t|\tcellular organisms\t|
2\t|\t131567\t|\tsuperkingdom\t|
2157\t|\t131567\t|\tsuperkingdom\t|
2759\t|\t131567\t|\tsuperkingdom\t|
1000\t|\t2\t|\tphylum\t|
1001\t|\t1000\t|\tspecies\t|
1002\t|\t1000\t|\tspecies\t|
1003\t|\t1000\t|\tspecies\t|
2000\t|\t2759\t|\tphylum\t|
2001\t|\t2000\t|\tspecies\t|
2002\t|\t2000\t|\tspecies\t|
9000\t|\t2157\t|\tphylum\t|
9001\t|\t9000\t|\tspecies\t|
9002\t|\t9000\t|\tspecies\t|
"""


class TestDirectionS4aAndPerSpeciesCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('cc'):
            raise unittest.SkipTest('C compiler unavailable')
        cls.build = tempfile.TemporaryDirectory()
        src = ROOT / 'blocks/nestedin13c_src'
        cls.test_phylo = Path(cls.build.name) / 'test_phylo'
        cls.nested_bin = Path(cls.build.name) / 'nestedin13c'
        subprocess.run(
            ['cc', '-O2', '-std=gnu11', '-D_GNU_SOURCE', '-o', str(cls.test_phylo),
             str(src / 'test_phylo.c'), str(src / 'util.c'), str(src / 'taxonomy.c'), str(src / 'phylo.c'),
             '-lm', '-lpthread'],
            check=True, capture_output=True,
        )
        subprocess.run(
            ['cc', '-O2', '-std=gnu11', '-D_GNU_SOURCE', '-o', str(cls.nested_bin),
             *[str(src / f) for f in ('main.c', 'hgt.c', 'newick.c', 'phylo.c', 'taxonomy.c', 'util.c')],
             '-lm', '-lpthread'],
            check=True, capture_output=True,
        )

    @classmethod
    def tearDownClass(cls):
        cls.build.cleanup()

    def run_phylo(self, newick: str, root_method: str = 'mad', og_arg: str = '', extra_env: dict | None = None):
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            (tdp / 'nodes.dmp').write_text(NODES_DMP)
            (tdp / 'tree.nwk').write_text(newick + '\n')
            env = dict(os.environ)
            for k in ('HGT_DIRECTION_MEMBER_AUDIT', 'HGT_FACTOR_A_LOCAL_SPINE',
                      'HGT_FACTOR_B_TIP_TAXA_FILE', 'HGT_FACTOR_C_AUTO_OUTGROUP'):
                env.pop(k, None)
            if extra_env:
                env.update(extra_env)
            res = subprocess.run(
                [str(self.test_phylo), str(tdp / 'tree.nwk'), root_method, og_arg, str(tdp / 'nodes.dmp')],
                env=env, capture_output=True, text=True, check=True,
            )
            root_status, role, meta = '', -99, ''
            for ln in res.stdout.splitlines():
                if ln.startswith('ROOT\t'):
                    root_status = ln.split('\t')[1]
                elif ln.startswith('DIRECTION\t'):
                    parts = ln.split('\t', 2)
                    role = int(parts[1])
                    meta = parts[2]
            return root_status, role, meta

    def test_1_s4a_default_local_spine_and_multicopy_interleaving(self):
        # Basal cls=4 cousin: F0 opt-out returns 0, S4a default returns 1 (asReceptor)
        nwk1 = '((Donor--b3@@1003:0.20,Out--o1@@9001:0.20)95:0.18,(Donor--b2@@1002:0.22,(Donor--b1@@1001:0.10,Host--q@@2001:0.10)96:0.12)95:0.18);'
        _, r_f0, m_f0 = self.run_phylo(nwk1, extra_env={'HGT_FACTOR_A_LOCAL_SPINE': '0', 'HGT_FACTOR_C_AUTO_OUTGROUP': '0'})
        _, r_s4a, m_s4a = self.run_phylo(nwk1)
        self.assertEqual(r_f0, 0)
        self.assertIn('experimental-exact-members-v1', m_f0)
        self.assertEqual(r_s4a, 1)
        self.assertIn('s4a-local-spine-strict-v1', m_s4a)

        # Multi-copy recipient interleaved with donor b1 under 2 distinct outer donor clades (b2, b3)
        nwk2 = '(((((Host--q@@2001:0.06,Donor--b1@@1001:0.06)92:0.04,Host--h2@@2002:0.10)94:0.06,Donor--b2@@1002:0.16)96:0.08,Donor--b3@@1003:0.24)96:0.20,(Out--o1@@9001:0.20,Out--o2@@9002:0.20)95:0.20);'
        _, r_mc, _ = self.run_phylo(nwk2)
        self.assertEqual(r_mc, 1)

        # Interleaving with only 1 outer donor clade MUST stay unresolved (0)
        nwk3 = '((((Host--q@@2001:0.06,Donor--b1@@1001:0.06)92:0.06,Host--h2@@2002:0.10)94:0.10,Donor--b2@@1002:0.20)96:0.20,(Out--o1@@9001:0.20,Out--o2@@9002:0.20)96:0.20);'
        _, r_one, _ = self.run_phylo(nwk3)
        self.assertEqual(r_one, 0)

        # Symmetric multiple-transfer interleaving MUST stay unresolved (0)
        nwk4 = '(((Host--q@@2001:0.08,Donor--b1@@1001:0.08)95:0.10,(Host--h2@@2002:0.08,Donor--b2@@1002:0.08)95:0.10)95:0.20,(Out--o1@@9001:0.20,Out--o2@@9002:0.20)96:0.20);'
        _, r_sym, _ = self.run_phylo(nwk4)
        self.assertEqual(r_sym, 0)

    def test_2_factor_b_gtdb_override_and_missing_file_fallback(self):
        nwk = '(((Host--q@@2001:0.06,Donor--b1@@1001:0.06)95:0.08,Donor--b2@@1001:0.14)96:0.20,(Out--o1@@9001:0.20,Out--o2@@9002:0.20)96:0.20);'
        _, r_missing, _ = self.run_phylo(nwk, extra_env={'HGT_FACTOR_B_TIP_TAXA_FILE': '/nonexistent/gtdb.tsv'})
        self.assertEqual(r_missing, 0)
        with tempfile.NamedTemporaryFile('w', suffix='.tsv', delete=False) as tf:
            tf.write('# comment\nmalformed_no_tab\nDonor--b1@@1001\tGTDB_1\nDonor--b2@@1001\tGTDB_2\n')
            tp = tf.name
        try:
            _, r_gtdb, _ = self.run_phylo(nwk, extra_env={'HGT_FACTOR_B_TIP_TAXA_FILE': tp})
            self.assertEqual(r_gtdb, 1)
        finally:
            os.unlink(tp)

    def test_3_factor_c_root_flip_zero_distance_and_optin_tag(self):
        nwk_sym = '((Host--h2@@2002:1.20,Host--q@@2001:0.05)96:0.04,(Donor--b1@@1001:0.05,Donor--b2@@1002:1.20)96:0.04);'
        _, r_sym, _ = self.run_phylo(nwk_sym)
        self.assertEqual(r_sym, 0)

        nwk_zero = '(((Host--q@@2001:0.0,Donor--b1@@1001:0.0)95:0.0,Donor--b2@@1002:0.0)96:0.0,(Out--o1@@9001:0.0,Out--o2@@9002:0.0)96:0.0);'
        st_z, r_z, m_z = self.run_phylo(nwk_zero, extra_env={'HGT_FACTOR_C_AUTO_OUTGROUP': '2'})
        self.assertEqual(st_z, 'zero_distance_tree')
        self.assertEqual(r_z, 0)
        self.assertIn('s4b-local-spine-outgroup-assist-v1', m_z)

    def test_4_factor_d_timetree_semantic_error_and_coexistence_veto(self):
        sem = parse_timetree_boundary({'taxid': 1, 'http_status': 200, 'response': {'error': 'MRCA node not found'}}, 1)
        self.assertEqual(sem['status'], 'unavailable')
        self.assertIn('semantic_error', sem['missing_reason'])

        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            tax = tdp / 'routinedatabase/taxdump'
            tax.mkdir(parents=True)
            (tax / 'nodes.dmp').write_text(
                NODES_DMP + '2010\t|\t2000\t|\torder\t|\n2011\t|\t2010\t|\tspecies\t|\n2012\t|\t2010\t|\tspecies\t|\n'
            )
            tt = tdp / 'routinedatabase/timetree_boundaries'
            tt.mkdir()
            # Young clade 2010 stem ancestor 2000 max age = 120 Mya; ancient clade 2759 crown min age = 1500 Mya
            (tt / '2000.json').write_text(json.dumps({
                'taxid': 2000, 'http_status': 200,
                'response': {'taxon_id': 2000, 'adjusted_age': 100.0, 'precomputed_age': 110.0, 'ci_low': 80.0, 'ci_high': 120.0}
            }))
            (tt / '2759.json').write_text(json.dumps({
                'taxid': 2759, 'http_status': 200,
                'response': {'taxon_id': 2759, 'adjusted_age': 1600.0, 'precomputed_age': 1650.0, 'ci_low': 1500.0, 'ci_high': 1800.0}
            }))
            tg = LightweightTaxGraph.from_dbpath(tdp)
            tw = TimeWindowEvaluator(tg, tt)
            # Both directions feasible when P=Bacteria(1000) -> Q=2010
            res_both = tw.evaluate_candidate('2010', '1000', ['q1@@2011', 'q2@@2012'], ['b1@@1001', 'b2@@1002'], 'unresolved', 1, 1, 2)
            self.assertEqual(res_both['new_role'], 'unresolved')
            # Young clade 2010 (origin_max=120 Mya) CANNOT donate to ancient Eukaryota crown 2759 (entry_min=1500 Mya)!
            res_veto = tw.evaluate_candidate('2010', '2759', ['q1@@2011', 'q2@@2012'], ['e1@@2001', 'e2@@2002'], 'asDonor', 0, 2, 2)
            self.assertEqual(res_veto['new_role'], 'unresolved')
            self.assertIn('vetoed_asDonor', res_veto['time_action'])

    def test_5_factor_e_optin_local_dtl_reconciliation_and_provenance(self):
        s_ch = {0: [1, 2], 1: [3, 4], 4: [5, 6], 2: [7, 8], 3: [], 5: [], 6: [], 7: [], 8: []}
        s_ln = {3: 'B1', 5: 'B2', 6: 'B3', 7: 'E1', 8: 'E2'}
        g_ch = {0: [1, 2], 2: [3, 4], 4: [5, 6], 6: [7, 8], 1: [], 3: [], 5: [], 7: [], 8: []}
        g_ls = {1: 'B1', 3: 'B2', 5: 'B3', 7: 'E1', 8: 'E2'}
        res = exact_dl_vs_dtl_reconcile(g_ch, 0, g_ls, s_ch, 0, s_ln, {'E1', 'E2'}, {'B1', 'B2', 'B3'})
        self.assertEqual(res['dtl_direction'], 'asReceptor')
        self.assertGreaterEqual(res['delta_dl_minus_dtl'], 3.0)

        # End-to-end opt-in vs default check via assess_info_file:
        # Tree with zero internal support (<70) so topological S4a stays unresolved, while rooted clade has clear 3-donor nesting for DTL!
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            work = base / 'dtl_dir'
            (work / 'treedir').mkdir(parents=True)
            db = base / 'db'
            tax = db / 'routinedatabase/taxdump'
            tax.mkdir(parents=True)
            (tax / 'nodes.dmp').write_text(NODES_DMP)
            (tax / 'names.dmp').write_text(
                ''.join(f'{t}\t|\tTax_{t}\t|\t\t|\tscientific name\t|\n' for t in (1, 131567, 2, 2157, 2759, 1000, 1001, 1002, 1003, 2000, 2001, 2002, 9000, 9001))
            )
            (db / 'routinedatabase/taxonomy').symlink_to(tax)
            # High outer support (95) so nestedin13c finds candidate, low inner support (50 < 70) so topological vote=0!
            nwk = '(Out--o1@@9001:0.5,(Donor--b3@@1003:0.2,(Donor--b2@@1002:0.15,(Donor--b1@@1001:0.1,(Host--q@@2001:0.05,Host--h2@@2002:0.05)95:0.1)50:0.1)50:0.1)95:0.3);'
            (work / 'treedir/Host--q@@2001.treefile').write_text(nwk + '\n')
            (work / 'Query_sequences_id.txt').write_text('n__1@@2001\tHost--q@@2001\tq\tp.faa\n')
            (work / 'Database_sequences_id.txt').write_text('')
            og = base / 'og.txt'
            og.write_text('Out--o1@@9001\n')
            subprocess.run(
                [str(self.nested_bin), '-dbpath', str(db / 'routinedatabase'), '-dir', str(work / 'treedir'),
                 '-don', 'Donor', '-opt', 'Host', '-ign', 'Out', '-cut', '70',
                 '-ssn', '0', '-asn', '1', '-ogs', '0', '-mrn', '0', '-mdn', '0',
                 '--root-method', 'outgroup', '--root-outgroup', str(og)],
                check=True, capture_output=True, text=True,
            )
            info = work / 'HGT_dtl.info.txt'
            # Default S4a (local_dtl=False): stays unresolved!
            assess_info_file(info, work, work, db, local_dtl=False)
            with (work / 'HGT_direction_info.tsv').open() as fh:
                r_def = list(csv.DictReader(fh, delimiter='\t'))[0]
            self.assertEqual(r_def['DirectionStatus'], 'unresolved')

            # Opt-in --direction-local-dtl (local_dtl=True): promotes to asReceptor with explicit opt-in provenance!
            assess_info_file(info, work, work, db, local_dtl=True)
            with (work / 'HGT_direction_info.tsv').open() as fh:
                r_opt = list(csv.DictReader(fh, delimiter='\t'))[0]
            self.assertEqual(r_opt['DirectionMethod'], 'optin-local-dtl-reconciliation-v1')
            self.assertEqual(r_opt['DirectionReason'], 'local_dtl_beats_dl_invariant')
            row_info = list(csv.reader(io.StringIO(info.read_text()), delimiter='\t'))[1]
            self.assertEqual(row_info[1], 'asReceptor')

    def test_6_per_species_args_resets_case_and_case_id_for_step4_codonusage(self):
        with tempfile.TemporaryDirectory() as td:
            sp_dir = Path(td) / 'SpeciesA_dir'
            sp_dir.mkdir()
            # Empty HGTids.txt -> step4_codonusage should cleanly print SKIP and return without looking for .progress/step3/case1..500!
            (sp_dir / 'HGTids.txt').write_text('')
            args = SimpleNamespace(
                workdir=td,
                case=500,
                case_id=0,
                fls=['SpeciesA.faa'],
                ids=['3702'],
                gnms=['SpeciesA.fna'],
                gff_flag='gff3',
                gffs=['SpeciesA.gff3'],
                gff3='SpeciesA.gff3',
                gtf=None,
                gff=None,
                hid_species={},
                species_stems=['SpeciesA'],
            )
            sp = caller_steps.per_species_args(args, 0, 'SpeciesA')
            self.assertEqual(sp.case, 0)
            self.assertEqual(sp.case_id, 0)
            # Must NOT raise SystemExit(2) from merge_step3!
            caller_steps.step4_codonusage(sp)

    def test_7_legacy_manifest_compatible_with_new_direction_defaults(self):
        args = SimpleNamespace(
            db='/db', id='3702', gnm=None, gff3=None, gtf=None, gff=None, fl='a.faa',
            donor=None, optional=None, cutoff=0.0, ignore='',
            root_method='mad', root_outgroup=None, root_window=0.05,
            gtdb_tip_taxa=None, timetree_dir=None,
            direction_outgroup_assist=False, direction_local_dtl=False,
            ssnode=2, asnode=2, outgroupsize=3, minimalReceptorNumber=2, minimalDonorNumber=2,
            minAI=0.0, minHU=0.0, minHBL=0.0, minCH=0.0, taxonresolution=3, flank_n=1,
            tt=None, py=100, cs=50, sf=10, sst='diamond', ex=True, pdelta=0.0, pdelta_n=3,
            prefilter='fast', pfhu=30.0, pfai=0.0, pfchs=60.0, pfskip=-1, pft=0, pfrank='family',
            pfminrank='phylum', shared_cache_dir=None,
            no_probe=False, no_throttle=False, probe_gain=0.05, probe_max_th=16, probe_step2=False,
            max_active_cases=0, node_scratch=False, case=10,
        )
        cur_cfg = family_flow.config(args, 'multigenomes')
        legacy_params = dict(cur_cfg['parameters'])
        for k in ('gtdb_tip_taxa', 'timetree_dir', 'direction_outgroup_assist', 'direction_local_dtl'):
            legacy_params.pop(k, None)
        saved_manifest = {
            'case_n': 10, 'requested': 10, 'max_active_cases': 10, 'node_scratch': False,
            'config': {'mode': 'multigenomes', 'parameters': legacy_params},
        }
        family_flow.check_config(args, 'multigenomes', saved_manifest)


if __name__ == '__main__':
    unittest.main()
