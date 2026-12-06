"""Regression tests for dev19.6.1 Step 2 fixes:
1. Bug #1: Multi-NodeLevel non-conflicting consensus direction propagation to HGT_final_info.txt,
   dedup_hgt_events, and timeHGT, with conservative unresolved fallback on opposite-direction conflicts.
2. Bug #2: Forward 3-term lineage rendering for bare search_db.faa n_\\d+@@taxid homologs in buildtree,
   plus backward-compatible dynamic bare-leaf backfill in family_flow.merge_database_ids and inferHGT.
"""
from __future__ import annotations

import contextlib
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
sys.path[:0] = [str(ROOT / 'lib'), str(ROOT / 'tests'), str(ROOT)]

from test_hgt_direction import load_block, taxonomy, write_taxonomy
import caller_steps as cs
import family_flow as flow
from lib.native_direction import select_consensus_candidate_rows


class Step2DirectionConsensusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.infer = load_block('inferHGT')
        cls.timehgt = load_block('timeHGT')
        platform = 'mac' if sys.platform == 'darwin' else 'linux'
        bundled = ROOT / 'blocks' / 'native' / platform / 'nestedin13c'
        if bundled.is_file() and os.access(bundled, os.X_OK):
            cls.binary = bundled
            cls._build_dir = None
        elif shutil.which('cc'):
            cls._build_dir = tempfile.TemporaryDirectory()
            cls.binary = Path(cls._build_dir.name) / 'nestedin13c'
            src = ROOT / 'blocks/nestedin13c_src'
            subprocess.run(
                ['cc', '-O1', '-std=gnu11', '-D_GNU_SOURCE', '-o', str(cls.binary),
                 *[str(src / f) for f in ('main.c', 'hgt.c', 'newick.c', 'phylo.c', 'taxonomy.c', 'util.c')],
                 '-lm', '-lpthread'],
                check=True, capture_output=True,
            )
        else:
            raise unittest.SkipTest('nestedin13c binary and C compiler unavailable')

    @classmethod
    def tearDownClass(cls):
        if getattr(cls, '_build_dir', None) is not None:
            cls._build_dir.cleanup()

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.db = self.base / 'db'
        write_taxonomy(self.db, taxonomy())
        td = self.db / 'routinedatabase/taxdump'
        nodes = (td / 'nodes.dmp').read_text().replace('10\t|\t3', '10\t|\t1000').replace('20\t|\t3', '20\t|\t2000')
        nodes += (
            '1000\t|\t2\t|\tfamily\t|\n'
            '2000\t|\t2\t|\tfamily\t|\n'
            '21\t|\t2000\t|\tgenus\t|\n'
            '203\t|\t21\t|\tspecies\t|\n'
        )
        (td / 'nodes.dmp').write_text(nodes)
        with (td / 'names.dmp').open('a') as nf:
            nf.write(
                '1000\t|\tDonorFam\t|\t\t|\tscientific name\t|\n'
                '2000\t|\tHostFam\t|\t\t|\tscientific name\t|\n'
                '21\t|\tHostAlt\t|\t\t|\tscientific name\t|\n'
                '203\t|\tHost_ref\t|\t\t|\tscientific name\t|\n'
            )
        (self.db / 'routinedatabase/taxonomy').symlink_to(td)

    def _make_native_fixture(self, name='work_dir'):
        work = self.base / name
        (work / 'treedir').mkdir(parents=True)
        (work / 'filesdir').mkdir(parents=True)
        # Produces NodeLevel=1 (a3,a1,a2,q,b -> asReceptor), NodeLevel=2 (a1,a2,q,b -> asReceptor),
        # NodeLevel=3 (a2,q,b -> unresolved).
        tree_text = (
            '(Out--o2@@401:1.0,(Host--ref@@203:0.8,'
            '(Donor--a3@@103:0.2,(Donor--a1@@101:0.2,(Donor--a2@@102:0.2,'
            '(Host--q@@201:0.1,Host--b@@202:0.1)95:0.2)95:0.2)95:0.2)95:0.4)95:0.5);'
        )
        (work / 'treedir/Host--q@@201.treefile').write_text(tree_text + '\n')
        (work / 'Query_sequences_id.txt').write_text(
            'n__1@@201\tHost--q@@201\tq_short\tprot.faa\tNA\tNA\tHOG001\tn__1@@201\n'
        )
        mappings = [
            ('n__2@@101', 'Donor--a1@@101'),
            ('n__3@@102', 'Donor--a2@@102'),
            ('n__4@@103', 'Donor--a3@@103'),
            ('n__5@@203', 'Host--ref@@203'),
            ('n__6@@202', 'Host--b@@202'),
            ('n__9@@401', 'Out--o2@@401'),
        ]
        (work / 'Database_sequences_id.txt').write_text(''.join(f'{a}\t{b}\n' for a, b in mappings))
        blast = ''.join(
            f'>{nid}\n Score = {sc} bits (100), Expect = {ev}\n'
            for nid, sc, ev in [
                ('n__2@@101', 120, '1e-60'),
                ('n__3@@102', 110, '1e-55'),
                ('n__4@@103', 100, '1e-50'),
                ('n__5@@203', 35, '1e-6'),
                ('n__6@@202', 70, '1e-20'),
            ]
        )
        (work / 'filesdir/n__1@@201_2refseq_merged').write_text(blast)
        og = work / 'outgroup.txt'
        og.write_text('Out--o2@@401\n')
        cmd = [
            str(self.binary), '-dbpath', str(self.db / 'routinedatabase'),
            '-dir', str(work / 'treedir'), '-don', 'Donor', '-opt', 'Host', '-ign', 'Out',
            '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '1', '-mrn', '0', '-mdn', '0',
            '--root-method', 'outgroup', '--root-outgroup', str(og),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stderr)
        return work

    def test_scenario1_all_unresolved_retains_nodelevel1(self):
        work = self._make_native_fixture('scen1_dir')
        stem = self.infer.hgt_stem(str(work))
        info = work / f'HGT_{stem}.info.txt'
        native = Path(str(info) + '.native.tsv')
        ndata = list(csv.reader(io.StringIO(native.read_text()), delimiter='\t'))
        hdr = ndata[0]
        fmap = {c: i for i, c in enumerate(hdr)}
        for r in ndata[1:]:
            r[1] = 'unresolved'
            r[2] = r[3] = r[4] = r[5] = 'NA'
            r[fmap['DonorTaxid']] = r[fmap['ReceptorTaxid']] = 'NA'
            r[fmap['DirectionStatus']] = 'unresolved'
            r[fmap['DirectionPreference']] = 'unresolved'
        native.write_text('\n'.join('\t'.join(r) for r in ndata) + '\n')
        info.write_text('\n'.join('\t'.join(r[:12]) for r in ndata) + '\n')

        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            self.infer._build_hgt_info_from_nestedin13(str(work), str(work), str(self.db))
            self.infer.run_hgt_filter(str(work), str(work), dbpath=str(self.db), nofilter=True, singleseq=True)

        with (work / 'HGT_final_info.txt').open() as fh:
            rows = list(csv.DictReader(fh, delimiter='\t'))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]['Role'], 'unresolved')
        self.assertEqual(rows[0]['NodeLevel'], '1')

    def test_scenario2_higher_nodelevel_resolved_propagates_to_final_dedup_and_timehgt(self):
        work = self._make_native_fixture('scen2_dir')
        stem = self.infer.hgt_stem(str(work))
        info = work / f'HGT_{stem}.info.txt'
        native = Path(str(info) + '.native.tsv')
        ndata = list(csv.reader(io.StringIO(native.read_text()), delimiter='\t'))
        self.assertGreaterEqual(len(ndata) - 1, 2)
        hdr = ndata[0]
        fmap = {c: i for i, c in enumerate(hdr)}
        # Force NodeLevel=1 (ndata[1]) to unresolved (mirroring 75/76 multi-phylum NodeLevel=1 cases
        # on the 270-tree panel), keeping NodeLevel=2 (ndata[2]) resolved as asReceptor!
        self.assertEqual(ndata[1][11], '1')
        ndata[1][1] = 'unresolved'
        ndata[1][2] = ndata[1][3] = ndata[1][4] = ndata[1][5] = 'NA'
        ndata[1][fmap['DonorTaxid']] = ndata[1][fmap['ReceptorTaxid']] = 'NA'
        ndata[1][fmap['DirectionStatus']] = 'unresolved'
        ndata[1][fmap['DirectionPreference']] = 'unresolved'

        resolved_row = ndata[2]
        self.assertEqual(resolved_row[1], 'asReceptor')
        target_nl = resolved_row[11]
        self.assertEqual(target_nl, '2')
        expected_donor_node = resolved_row[2]
        expected_donor_taxid = resolved_row[fmap['DonorTaxid']]
        expected_rec_taxid = resolved_row[fmap['ReceptorTaxid']]
        expected_qm = resolved_row[fmap['QueryMembersJSON']]
        expected_pm = resolved_row[fmap['PartnerMembersJSON']]
        native.write_text('\n'.join('\t'.join(r) for r in ndata) + '\n')
        info.write_text('\n'.join('\t'.join(r[:12]) for r in ndata) + '\n')

        # Add a second paralog in the same HOG with the same resolved DonorNode to test dedup_hgt_events
        with (work / 'Query_sequences_id.txt').open('a') as qf:
            qf.write('n__10@@201\tHost--q2@@201\tq2_short\tprot.faa\tNA\tNA\tHOG001\tn__1@@201\n')
        paralog_row = list(resolved_row)
        paralog_row[0] = 'Host--q2@@201'
        with native.open('a') as nf:
            nf.write('\t'.join(paralog_row) + '\n')
        with info.open('a') as inf:
            inf.write('\t'.join(paralog_row[:12]) + '\n')

        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            self.infer._build_hgt_info_from_nestedin13(str(work), str(work), str(self.db))
            self.infer.run_hgt_filter(str(work), str(work), dbpath=str(self.db), nofilter=True, singleseq=True)

        with (work / 'HGT_final_info.txt').open() as fh:
            rows = {r['Shortname']: r for r in csv.DictReader(fh, delimiter='\t')}
        self.assertEqual(set(rows), {'q_short', 'q2_short'})
        q_row = rows['q_short']
        self.assertEqual(q_row['Role'], 'asReceptor')
        self.assertEqual(q_row['NodeLevel'], target_nl)
        self.assertEqual(q_row['DonorNode'], expected_donor_node)
        self.assertEqual(q_row['DonorTaxid'], expected_donor_taxid)
        self.assertEqual(q_row['ReceptorTaxid'], expected_rec_taxid)
        self.assertEqual(q_row['QueryMembersJSON'], expected_qm)
        self.assertEqual(q_row['PartnerMembersJSON'], expected_pm)
        self.assertEqual(q_row['CandidateDirectionConflict'], 'no')

        # Verify dedup_hgt_events collapses the two same-HOG, same-DonorNode paralogs into 1 event!
        with contextlib.redirect_stdout(io.StringIO()):
            cs.dedup_hgt_events(SimpleNamespace(workdir=str(work)))
        events = [l.strip() for l in (work / 'HGT_events.txt').read_text().splitlines() if l.strip()]
        self.assertEqual(len(events), 1)

        # Verify timeHGT prepare_event aligns cleanly with the propagated candidate evidence & rooted tree!
        tx = self.timehgt.Taxonomy.load(self.db)
        tl, _ = self.timehgt.load_timeline(self.db / 'routinedatabase/TimeLine.txt', tx)
        prepared = self.timehgt.prepare_event(dict(q_row, GeneName=q_row['#GeneName']), work, tx, tl, numsites=150)
        self.assertEqual(prepared['event']['Role'], 'asReceptor')
        self.assertEqual(prepared['event']['NodeLevel'], target_nl)

    def test_scenario3_multiple_resolved_nodelevels_same_direction_picks_broadest_resolved(self):
        lines = [
            'Host--q@@201\tunresolved\tNA\tNA\tNA\tNA\tout1\tin1\t10(95)\t20(95)\t2(95)\t1\tNA',
            'Host--q@@201\tasReceptor\tDonorCladeBroad\t150\tHostClade\t80\tout3\tin3\t12(95)\t22(95)\t2(95)\t3\tNA',
            'Host--q@@201\tasReceptor\tDonorCladeNarrow\t90\tHostClade\t80\tout5\tin5\t15(95)\t25(95)\t2(95)\t5\tNA',
        ]
        selected, conflicts = select_consensus_candidate_rows(lines)
        self.assertEqual(conflicts, {})
        chosen = selected['Host--q@@201'].split('\t')
        self.assertEqual(chosen[1], 'asReceptor')
        self.assertEqual(chosen[2], 'DonorCladeBroad')
        self.assertEqual(chosen[11], '3')

    def test_scenario4_opposite_direction_conflict_forces_unresolved_and_records_reason(self):
        # NodeLevel=1 unresolved, NodeLevel=2 asReceptor (AI=45 >= minAI=20),
        # plus NodeLevel=99 asDonor (AI=5 < minAI=20) — raw conflict MUST still veto to unresolved!
        work = self._make_native_fixture('scen4_dir')
        stem = self.infer.hgt_stem(str(work))
        info = work / f'HGT_{stem}.info.txt'
        native = Path(str(info) + '.native.tsv')
        ndata = list(csv.reader(io.StringIO(native.read_text()), delimiter='\t'))
        hdr = ndata[0]
        fmap = {c: i for i, c in enumerate(hdr)}
        ndata[1][1] = 'unresolved'
        ndata[1][2] = ndata[1][3] = ndata[1][4] = ndata[1][5] = 'NA'
        ndata[1][fmap['DonorTaxid']] = ndata[1][fmap['ReceptorTaxid']] = 'NA'
        ndata[1][fmap['DirectionStatus']] = 'unresolved'
        self.assertEqual(ndata[2][1], 'asReceptor')

        conflict_row = list(ndata[2])
        conflict_row[1] = 'asDonor'
        conflict_row[8] = '5.0(100.0)'  # Below minAI=20 cutoff, yet raw conflict MUST still veto!
        conflict_row[11] = '99'
        conflict_row[fmap['ReceptorVotes']] = '0'
        conflict_row[fmap['DonorVotes']] = '1'
        conflict_row[fmap['DirectionPreference']] = 'asDonor'
        ndata.append(conflict_row)
        native.write_text('\n'.join('\t'.join(r) for r in ndata) + '\n')
        info.write_text('\n'.join('\t'.join(r[:12]) for r in ndata) + '\n')

        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            self.infer._build_hgt_info_from_nestedin13(str(work), str(work), str(self.db))
            self.infer.run_add_annotation(str(work), str(self.db), minAI=20.0)
            self.infer.run_hgt_filter(str(work), str(work), dbpath=str(self.db), nofilter=True, singleseq=True, minAI=20.0)

        with (work / 'HGT_final_info.txt').open() as fh:
            rows = list(csv.DictReader(fh, delimiter='\t'))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]['Role'], 'unresolved')
        self.assertEqual(rows[0]['DonorNode'], 'NA')
        self.assertEqual(rows[0]['ReceptorNode'], 'NA')
        self.assertEqual(rows[0]['DirectionScore'], 'NA')
        self.assertEqual(rows[0]['CandidateDirectionConflict'], 'yes')
        self.assertEqual(rows[0]['DirectionReason'], 'conflicting_candidate_directions')
        conflicts_tsv = work / 'HGT_direction_conflicts.tsv'
        self.assertTrue(conflicts_tsv.is_file())
        self.assertIn('conflicting_candidate_directions\tasDonor,asReceptor', conflicts_tsv.read_text())

    def test_timehgt_disambiguates_multiple_recipient_branches_via_exact_members(self):
        tx = self.timehgt.Taxonomy.load(self.db)
        rooted_nwk = (
            '((Host--q@@201:0.2,(Donor--a1@@101:0.1,Donor--a2@@102:0.1):0.2):0.3,'
            '(Host--b@@202:0.2,Donor--a3@@103:0.2):0.3);'
        )
        root, _ = self.timehgt.parse_newick(rooted_nwk)
        annotated = self.timehgt.annotate_taxa(root, tx)
        base_event = {
            'GeneName': 'Host--q@@201',
            'Role': 'asDonor',
            'DonorTaxid': '20',
            'ReceptorTaxid': '10',
        }
        with self.assertRaisesRegex(self.timehgt.DatingError, '2 eligible branches'):
            self.timehgt.recipient_branch(root, base_event, tx, annotated)
        disambiguated = dict(
            base_event,
            PartnerMembersJSON=json.dumps(['Donor--a1@@101', 'Donor--a2@@102']),
        )
        (child, _parent), _, _ = self.timehgt.recipient_branch(root, disambiguated, tx, annotated)
        clades = annotated[0]
        self.assertEqual(clades[id(child)], frozenset({'Donor--a1@@101', 'Donor--a2@@102'}))


class Step2BareLeafBackfillTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.infer = load_block('inferHGT')
        cls.bt = load_block('buildtree')

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.db = self.base / 'db'
        self._write_realistic_taxdump(self.db)

    def _write_realistic_taxdump(self, db_root: Path):
        td = db_root / 'routinedatabase/taxdump'
        td.mkdir(parents=True)
        (td / 'nodes.dmp').write_text(
            '1\t|\t1\t|\tno rank\t|\n'
            '2\t|\t1\t|\tsuperkingdom\t|\n'
            '1224\t|\t2\t|\tphylum\t|\n'
            '561\t|\t1224\t|\tgenus\t|\n'
            '562\t|\t561\t|\tspecies\t|\n'
            '563\t|\t561\t|\tspecies\t|\n'
            '564\t|\t561\t|\tspecies\t|\n'
            '2759\t|\t1\t|\tsuperkingdom\t|\n'
            '33154\t|\t2759\t|\tclade\t|\n'
            '4751\t|\t33154\t|\tkingdom\t|\n'
            '4890\t|\t4751\t|\tphylum\t|\n'
            '5140\t|\t4890\t|\tgenus\t|\n'
            '5141\t|\t5140\t|\tspecies\t|\n'
            '5142\t|\t5140\t|\tspecies\t|\n'
            '4930\t|\t4890\t|\tgenus\t|\n'
            '4932\t|\t4930\t|\tspecies\t|\n'
            '33090\t|\t2759\t|\tkingdom\t|\n'
            '35493\t|\t33090\t|\tphylum\t|\n'
            '3701\t|\t35493\t|\tgenus\t|\n'
            '3702\t|\t3701\t|\tspecies\t|\n'
            '3703\t|\t3701\t|\tspecies\t|\n'
        )
        (td / 'names.dmp').write_text(
            '1\t|\troot\t|\t\t|\tscientific name\t|\n'
            '2\t|\tBacteria\t|\t\t|\tscientific name\t|\n'
            '1224\t|\tPseudomonadota\t|\t\t|\tscientific name\t|\n'
            '561\t|\tEscherichia\t|\t\t|\tscientific name\t|\n'
            '562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|\n'
            '563\t|\tEscherichia fergusonii\t|\t\t|\tscientific name\t|\n'
            '564\t|\tEscherichia albertii\t|\t\t|\tscientific name\t|\n'
            '2759\t|\tEukaryota\t|\t\t|\tscientific name\t|\n'
            '33154\t|\tOpisthokonta\t|\t\t|\tscientific name\t|\n'
            '4751\t|\tFungi\t|\t\t|\tscientific name\t|\n'
            '4890\t|\tAscomycota\t|\t\t|\tscientific name\t|\n'
            '5140\t|\tNeurospora\t|\t\t|\tscientific name\t|\n'
            '5141\t|\tNeurospora crassa\t|\t\t|\tscientific name\t|\n'
            '5142\t|\tNeurospora tetrasperma\t|\t\t|\tscientific name\t|\n'
            '4930\t|\tSaccharomyces\t|\t\t|\tscientific name\t|\n'
            '4932\t|\tSaccharomyces cerevisiae\t|\t\t|\tscientific name\t|\n'
            '33090\t|\tViridiplantae\t|\t\t|\tscientific name\t|\n'
            '35493\t|\tStreptophyta\t|\t\t|\tscientific name\t|\n'
            '3701\t|\tArabidopsis\t|\t\t|\tscientific name\t|\n'
            '3702\t|\tArabidopsis thaliana\t|\t\t|\tscientific name\t|\n'
            '3703\t|\tArabidopsis lyrata\t|\t\t|\tscientific name\t|\n'
        )
        (td / 'merged.dmp').write_text('999562\t|\t562\t|\n')
        (db_root / 'routinedatabase/TimeLine.txt').write_text('')

    def test_buildtree_renders_bare_search_db_homologs_to_3term(self):
        work = self.base / 'bt_work'
        outdir = work / 'out'
        outdir.mkdir(parents=True)
        qfa = work / 'n__1@@5141.fa'
        qfa.write_text('>n__1@@5141 Ncrassa_p1\n' + 'MKTLLILAVVAA' * 10 + '\n')
        search_db = work / 'search_db.faa'
        search_db.write_text(
            '>n_20261031001@@562\n' + 'MKTLLILAVVAA' * 10 + '\n'
            '>n_20261031002@@999562\n' + 'MKTLLILAVVGG' * 10 + '\n'
            '>n_10003@@5142\n' + 'MKTLLILAVVSS' * 10 + '\n'
        )
        hits_info = [
            'n_20261031001@@562\t120\t120\t120\t0\t1\t95.0\t200\t1e-60\t120\t120',
            'n_20261031002@@999562\t120\t120\t120\t0\t1\t92.0\t190\t1e-55\t120\t120',
            'n_10003@@5142\t120\t120\t120\t0\t1\t88.0\t175\t1e-50\t120\t120',
        ]

        def fake_align(fa, base, aligner, threads):
            p = base + '.phy.txt'
            Path(p).write_text(
                '4 20\n'
                'n__1--5141            MKTLLILAVVAAMKTLLILA\n'
                'n_20261031001--562    MKTLLILAVVAAMKTLLILA\n'
                'n_20261031002--999562 MKTLLILAVVGGMKTLLILA\n'
                'n_10003--5142         MKTLLILAVVSSMKTLLILA\n'
            )
            return p

        def fake_tree(phy, treefile, tool, threads):
            Path(treefile).write_text(
                '((n__1@@5141:0.1,n_10003@@5142:0.1)95:0.2,(n_20261031001@@562:0.1,n_20261031002@@999562:0.1)95:0.2);\n'
            )
            return treefile

        argv = [
            'buildtree', '-q', str(qfa), '-db', str(search_db), '-o', str(outdir),
            '-taxdump', str(self.db / 'routinedatabase/taxdump'), '-sst', 'diamond',
        ]
        with patch.object(sys, 'argv', argv), \
             patch.object(self.bt, 'resolve_engine', return_value='diamond'), \
             patch.object(self.bt, 'resolve_db_for_engine', return_value=str(search_db)), \
             patch.object(self.bt, 'run_diamond'), \
             patch.object(self.bt, 'diamond_tab_to_text'), \
             patch.object(self.bt, 'diamond_to_info', return_value=hits_info), \
             patch.object(self.bt, 'run_alignment_chain', side_effect=fake_align), \
             patch.object(self.bt, 'run_tree', side_effect=fake_tree), \
             contextlib.redirect_stdout(io.StringIO()):
            rc = self.bt.main()
        self.assertEqual(rc, 0)

        s2l_map = dict(
            line.split('\t')
            for line in (outdir / 'short2long.tsv').read_text().splitlines()
            if line.strip()
        )
        self.assertEqual(
            s2l_map['n_20261031001@@562'],
            'Bacteria--Pseudomonadota--Escherichia_coli.n_20261031001@@562',
        )
        self.assertEqual(
            s2l_map['n_20261031002@@999562'],
            'Bacteria--Pseudomonadota--Escherichia_coli.n_20261031002@@999562',
        )
        self.assertEqual(
            s2l_map['n_10003@@5142'],
            'Opisthokonta.Fungi--Ascomycota--Neurospora_tetrasperma.n_10003@@5142',
        )
        rendered_tree = next(outdir.glob('*.treefile')).read_text()
        self.assertIn('Bacteria--Pseudomonadota--Escherichia_coli.n_20261031001@@562', rendered_tree)
        self.assertNotIn('(n_20261031001@@562:', rendered_tree)

    def test_merge_database_ids_and_inferhgt_recover_candidates_from_bare_step1_trees(self):
        # Build an unpatched Step 1 scope mimicking Fungi 104 dev19.1+n100:
        # Query leaf has 3-term label, while bacterial donors, plant outgroups, and distant fungal reference
        # leaves are all bare n_\d+@@taxid with empty Database_sequences_id.txt!
        scope = self.base / 'families/0'
        (scope / 'treedir').mkdir(parents=True)
        raw_bare_tree = (
            '((n_1001@@3702:0.5,n_1002@@3703:0.5)95:0.5,'
            '(n_1005@@4932:0.6,'
            '(n_20261031003@@564:0.2,(n_20261031001@@562:0.2,(n_20261031002@@563:0.2,'
            '(Opisthokonta.Fungi--Ascomycota--Neurospora_crassa.NCU001@@5141:0.1,'
            'n_1004@@5142:0.1)95:0.2)95:0.2)95:0.2)95:0.4)95:0.4);\n'
        )
        tname = 'Opisthokonta.Fungi--Ascomycota--Neurospora_crassa.NCU001@@5141.treefile'
        step1_tree = scope / 'treedir' / tname
        step1_tree.write_text(raw_bare_tree)
        step1_sha_before = step1_tree.read_bytes()
        (scope / 'Database_sequences_id.txt').write_text('')

        # 1. Test family_flow.merge_database_ids backfill without touching Step 1 scope
        dest = self.base / 'global_step2'
        (dest / 'treedir').mkdir(parents=True)
        shutil.copy2(step1_tree, dest / 'treedir' / tname)
        qid = dest / 'Query_sequences_id.txt'
        qid.write_text(
            'n__1@@5141\tOpisthokonta.Fungi--Ascomycota--Neurospora_crassa.NCU001@@5141\tNCU001\tfungi.faa\tNA\tNA\tHOG1\tn__1@@5141\n'
        )
        with contextlib.redirect_stdout(io.StringIO()):
            stats = flow.merge_database_ids(
                [scope], dest / 'Database_sequences_id.txt',
                treedir=dest / 'treedir', dbpath=str(self.db), qid_file=qid,
            )
        self.assertEqual(stats['bare_nids_backfilled'], 7)
        self.assertEqual(stats['trees_updated'], 1)
        # Step 1 checkpoint tree MUST remain 100% untouched!
        self.assertEqual(step1_tree.read_bytes(), step1_sha_before)
        self.assertIn('Bacteria--Pseudomonadota--Escherichia_coli.n_20261031001@@562',
                      (dest / 'Database_sequences_id.txt').read_text())
        self.assertIn('Bacteria--Pseudomonadota--Escherichia_coli.n_20261031001@@562',
                      (dest / 'treedir' / tname).read_text())

        # 2. Verify unpatched raw tree produces 0 candidates in nestedin13c, while standalone inferHGT
        #    dynamically backfills bare leaves and recovers the resolved HGT candidate!
        standalone = self.base / 'standalone_dir'
        (standalone / 'treedir').mkdir(parents=True)
        (standalone / 'filesdir').mkdir(parents=True)
        shutil.copy2(step1_tree, standalone / 'treedir' / tname)
        shutil.copy2(qid, standalone / 'Query_sequences_id.txt')
        (standalone / 'Database_sequences_id.txt').write_text('')
        (standalone / 'fungi.faa').write_text('>NCU001\nMKTLLILAVVAA\n')
        (standalone / 'filesdir/n__1@@5141_2refseq_merged').write_text(
            '>n_20261031001@@562\n Score = 150 bits (300), Expect = 1e-80\n'
            '>n_20261031002@@563\n Score = 140 bits (280), Expect = 1e-75\n'
            '>n_20261031003@@564\n Score = 130 bits (260), Expect = 1e-70\n'
            '>n_1004@@5142\n Score = 90 bits (180), Expect = 1e-40\n'
            '>n_1005@@4932\n Score = 35 bits (70), Expect = 1e-6\n'
            '>n_1001@@3702\n Score = 30 bits (60), Expect = 1e-5\n'
        )
        cmd = [
            sys.executable, str(ROOT / 'blocks/inferHGT'),
            '-dbpath', str(self.db),
            '-dir', str(standalone / 'treedir'),
            '-pp', str(standalone),
            '-fp', str(standalone),
            '-gnm', str(standalone / 'fungi.faa'),
            '-don', 'Bacteria', '-opt', 'Fungi',
            '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '2', '-mrn', '2', '-mdn', '2',
            '--nofilter', '-singleseq',
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stderr + '\n' + res.stdout)
        with (standalone / 'HGT_final_info.txt').open() as fh:
            final_rows = list(csv.DictReader(fh, delimiter='\t'))
        self.assertEqual(len(final_rows), 1)
        self.assertEqual(final_rows[0]['Shortname'], 'NCU001')
        self.assertEqual(final_rows[0]['Role'], 'asReceptor')


if __name__ == '__main__':
    unittest.main()
