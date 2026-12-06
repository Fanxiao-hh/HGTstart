"""Regression tests for dev19.8.1 overlapping donor categories (Metazoa / Archaeplastida) hotfix:
1. Overlapping donor runs (-don Archaeplastida and -don Viridiplantae on Metazoa recipient trees
   containing both red and green algae) emitting identical 12-column candidate rows with differing
   PartnerMembersJSON in .native.tsv merge cleanly in ingest_native_info + --annotate-only,
   retaining the exact member superset regardless of donor execution order.
2. Same core_key rows with one resolved + one unresolved (zero opposite calls) preserve consensus.
3. Same core_key rows with opposite directions (asReceptor vs asDonor) conservatively scrub to
   Role=unresolved (conflicting_candidate_directions) and emit HGT_direction_conflicts.tsv.
4. Batched Swiss-Prot annotation deduplicates repeated multi-donor / multi-NodeLevel candidate rows
   into a single DIAMOND invocation.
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
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'lib'), str(ROOT / 'tests'), str(ROOT)]

from test_hgt_direction import load_block, write_taxonomy  # noqa: E402
from lib.native_direction import core_key, ingest_native_info  # noqa: E402
from lib.hgt_direction import Taxonomy, append_direction_columns  # noqa: E402


def _metazoa_archaeplastida_taxonomy():
    """Minimal taxonomy with Metazoa recipient + Archaeplastida (Viridiplantae + Rhodophyta) donors + Outgroup."""
    parent = {
        '1': '1',
        '2759': '1',       # Eukaryota (superkingdom)
        '33154': '2759',   # Opisthokonta (clade)
        '33208': '33154',  # Metazoa (kingdom)
        '6073': '33208',   # Cnidaria (phylum)
        '6083': '6073',    # Hydridae (family)
        '6087': '6083',    # Hydra vulgaris (query species)
        '45351': '6083',   # Nematostella (sister Metazoa species)
        '6089': '6073',    # Basal Metazoa reference species
        '33090': '2759',   # Viridiplantae (kingdom)
        '3041': '33090',   # Chlorophyta (phylum)
        '3052': '3041',    # Chlamydomonadaceae (family)
        '3055': '3052',    # Chlamydomonas reinhardtii (green alga 1)
        '3056': '3052',    # Volvox carteri (green alga 2)
        '35493': '33090',  # Streptophyta (phylum)
        '3702': '35493',   # Arabidopsis thaliana (green plant 3)
        '2763': '2759',    # Rhodophyta (phylum/kingdom)
        '2806': '2763',    # Florideophyceae (class)
        '2769': '2806',    # Chondrus crispus (red alga)
        '2': '1',          # Bacteria (superkingdom, external outgroup)
        '400': '2',        # OutPhylum (phylum)
        '401': '400',      # OutSpecies (species)
    }
    rank = {
        '1': 'no rank',
        '2759': 'superkingdom',
        '33154': 'clade',
        '33208': 'kingdom',
        '6073': 'phylum',
        '6083': 'family',
        '6087': 'species',
        '45351': 'species',
        '6089': 'species',
        '33090': 'kingdom',
        '3041': 'phylum',
        '3052': 'family',
        '3055': 'species',
        '3056': 'species',
        '35493': 'phylum',
        '3702': 'species',
        '2763': 'phylum',
        '2806': 'class',
        '2769': 'species',
        '2': 'superkingdom',
        '400': 'phylum',
        '401': 'species',
    }
    names = {
        '1': 'root',
        '2759': 'Eukaryota',
        '33154': 'Opisthokonta',
        '33208': 'Metazoa',
        '6073': 'Cnidaria',
        '6083': 'Hydridae',
        '6087': 'Hydra vulgaris',
        '45351': 'Nematostella vectensis',
        '6089': 'Acropora digitifera',
        '33090': 'Viridiplantae',
        '3041': 'Chlorophyta',
        '3052': 'Chlamydomonadaceae',
        '3055': 'Chlamydomonas reinhardtii',
        '3056': 'Volvox carteri',
        '35493': 'Streptophyta',
        '3702': 'Arabidopsis thaliana',
        '2763': 'Rhodophyta',
        '2806': 'Florideophyceae',
        '2769': 'Chondrus crispus',
        '2': 'Bacteria',
        '400': 'OutPhylum',
        '401': 'OutSpecies',
    }
    return Taxonomy(parent, rank, names, merged={})


class OverlappingDonorMetazoaFixTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.infer = load_block('inferHGT')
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
        write_taxonomy(self.db, _metazoa_archaeplastida_taxonomy())
        rdb = self.db / 'routinedatabase'
        (rdb / 'TimeLine.txt').write_text('x\tx\t33090\t1000\nx\tx\t33208\t700\n')
        (rdb / 'taxonomy').symlink_to(rdb / 'taxdump')

    def _prepare_metazoa_fixture(self, folder_name: str) -> Path:
        work = self.base / folder_name / 'global'
        (work / 'treedir').mkdir(parents=True)
        (work / 'filesdir').mkdir(parents=True)

        q_long = 'Opisthokonta.Metazoa--Cnidaria--Hydra_vulgaris.q1@@6087'
        # Tree contains BOTH red alga (Archaeplastida.Rhodophyta--...@@2769) AND green algae
        # (Archaeplastida.Viridiplantae--...@@3055/3056/3702).
        # Under -don Archaeplastida, the outer clade including Rhodophyta + Viridiplantae matches;
        # under -don Viridiplantae, only Viridiplantae matches — producing identical 12-col candidate
        # metrics when top-scoring MMSH_OUT (v1@@3055), MMSH_IN (m2@@45351), DonorNode, and NodeLevel match,
        # OR differing PartnerMembersJSON (with/without Rhodophyta)!
        red_leaf = 'Archaeplastida.Rhodophyta--Florideophyceae--Chondrus.r1@@2769'
        v3_leaf = 'Archaeplastida.Viridiplantae--Streptophyta--Arabidopsis.v3@@3702'
        v1_leaf = 'Archaeplastida.Viridiplantae--Chlorophyta--Chlamy.v1@@3055'
        v2_leaf = 'Archaeplastida.Viridiplantae--Chlorophyta--Volvox.v2@@3056'
        m2_leaf = 'Opisthokonta.Metazoa--Cnidaria--Nematostella.m2@@45351'
        mref_leaf = 'Opisthokonta.Metazoa--Cnidaria--Acropora.mref@@6089'

        tree_nwk = (
            f'(Out--o2@@401:1.0,({mref_leaf}:0.9,'
            f'({red_leaf}:0.3,({v3_leaf}:0.25,({v1_leaf}:0.2,({v2_leaf}:0.15,'
            f'({q_long}:0.1,{m2_leaf}:0.1)96:0.2)96:0.2)96:0.2)96:0.2)95:0.4)95:0.5);'
        )
        (work / 'treedir' / (q_long + '.treefile')).write_text(tree_nwk + '\n')
        (work / 'Query_sequences_id.txt').write_text(
            f'n__1@@6087\t{q_long}\tq1\t{work.parent / "metazoa.faa"}\tq1\tMULTIGENOMES\tHOG:M1\tNA\tNA\tTARGET\n'
        )
        (work.parent / 'metazoa.faa').write_text('>q1\n' + 'MKTW' * 15 + '\n')
        (work.parent / 'metazoa.fna').write_text('>chr1\n' + ('ATG' + 'AAA' * 59 + 'TAA') + '\n')
        (work / 'COREids.txt').write_text('')
        (work / '.hgtstart_step0.json').write_text('{"flank_locus_policy":"coding-v1"}\n')

        db_map = [
            ('n__10@@2769', red_leaf),
            ('n__11@@3702', v3_leaf),
            ('n__12@@3055', v1_leaf),
            ('n__13@@3056', v2_leaf),
            ('n__20@@45351', m2_leaf),
            ('n__21@@6089', mref_leaf),
            ('n__99@@401', 'Out--o2@@401'),
        ]
        (work / 'Database_sequences_id.txt').write_text(''.join(f'{a}\t{b}\n' for a, b in db_map))
        blast = ''.join(
            f'>{nid}\n Score = {sc} bits (100), Expect = {ev}\n'
            for nid, sc, ev in [
                ('n__12@@3055', 140, '1e-70'),  # top MMSH_OUT in BOTH Archaeplastida & Viridiplantae!
                ('n__13@@3056', 130, '1e-65'),
                ('n__11@@3702', 120, '1e-60'),
                ('n__10@@2769', 110, '1e-55'),
                ('n__20@@45351', 75, '1e-25'),
                ('n__21@@6089', 35, '1e-6'),
            ]
        )
        (work / 'filesdir/n__1@@6087_2refseq_merged').write_text(blast)
        return work

    def test_1_metazoa_overlapping_archaeplastida_and_viridiplantae_donors_end_to_end(self):
        for order_tag, donor_arg in [
            ('arch_then_vir', 'Archaeplastida,Viridiplantae'),
            ('vir_then_arch', 'Viridiplantae,Archaeplastida'),
        ]:
            with self.subTest(order=order_tag):
                work = self._prepare_metazoa_fixture(f'run_{order_tag}')
                og = work.parent / 'outgroup.txt'
                og.write_text('Out--o2@@401\n')

                # Run real inferHGT with overlapping -don Archaeplastida & Viridiplantae
                for d in donor_arg.split(','):
                    r = subprocess.run(
                        [str(self.binary), '-dbpath', str(self.db / 'routinedatabase'),
                         '-dir', str(work / 'treedir'), '-don', d, '-opt', 'Metazoa', '-ign', 'Out',
                         '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '1', '-mrn', '0', '-mdn', '0',
                         '--root-method', 'outgroup', '--root-outgroup', str(og)],
                        capture_output=True, text=True,
                    )
                    self.assertEqual(r.returncode, 0, r.stderr)

                # Also explicitly inject an exact-core_key pair where NodeLevel=1 has identical first 12 columns
                # (DonorNode=Viridiplantae) while PartnerMembersJSON differs (red+green vs green-only),
                # matching the exact 60,700-row production failure signature!
                info_p = work / 'HGT_global.info.txt'
                nat_p = work / 'HGT_global.info.txt.native.tsv'
                nat_rows = list(csv.reader(io.StringIO(nat_p.read_text()), delimiter='\t'))
                nat_hdr = nat_rows[0]
                pm_idx = nat_hdr.index('PartnerMembersJSON')

                # Find a Viridiplantae row and synthesize its exact-12-col Archaeplastida superset twin
                vir_row = next(r for r in nat_rows[1:] if 'Viridiplantae' in '\t'.join(r[:12]) or len(r) == len(nat_hdr))
                superset_twin = list(vir_row)
                orig_pm = json.loads(vir_row[pm_idx])
                red_leaf = 'Archaeplastida.Rhodophyta--Florideophyceae--Chondrus.r1@@2769'
                if red_leaf not in orig_pm:
                    superset_twin[pm_idx] = json.dumps([red_leaf] + orig_pm)
                else:
                    # Subset twin without red_leaf
                    superset_twin[pm_idx] = json.dumps([x for x in orig_pm if x != red_leaf])
                self.assertEqual(core_key(vir_row), core_key(superset_twin))
                self.assertNotEqual(vir_row[12:], superset_twin[12:])

                with info_p.open('a') as fi:
                    fi.write('\t'.join(superset_twin[:12]) + '\n')
                with nat_p.open('a') as fn:
                    fn.write('\t'.join(superset_twin) + '\n')

                # Execute full --annotate-only via inferHGT (must NOT raise Conflicting native evidence!)
                env_patch = dict(os.environ)
                env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')
                res_ann = subprocess.run(
                    [sys.executable, str(ROOT / 'blocks/inferHGT'),
                     '-dbpath', str(self.db), '-pp', str(work),
                     '-gnm', str(work.parent / 'metazoa.fna'),
                     '-fl', str(work.parent / 'metazoa.faa'),
                     '-target', 'n__1@@6087', '--nofilter', '-thd', '2', '--annotate-only'],
                    env=env_patch, capture_output=True, text=True,
                )
                self.assertEqual(res_ann.returncode, 0, res_ann.stderr + '\n' + res_ann.stdout)

                final_p = work / 'HGT_final_info.txt'
                self.assertTrue(final_p.is_file())
                with final_p.open() as f:
                    f_rows = list(csv.DictReader(f, delimiter='\t'))
                self.assertEqual(len(f_rows), 1)
                self.assertEqual(f_rows[0]['Role'], 'asReceptor')
                self.assertEqual(f_rows[0]['CandidateDirectionConflict'], 'no')

                # Verify merged PartnerMembersJSON in HGT_direction_info.tsv / DirectionEvidence retains red_leaf superset!
                ev_json = json.loads((work / f_rows[0]['DirectionEvidence']).read_text())
                merged_pm = json.loads(ev_json['PartnerMembersJSON'])
                self.assertIn(red_leaf, merged_pm)

    def test_2_same_core_key_resolved_plus_unresolved_preserves_resolved_and_unions_members(self):
        work = self._prepare_metazoa_fixture('res_plus_unres')
        og = work.parent / 'outgroup.txt'
        og.write_text('Out--o2@@401\n')
        subprocess.run(
            [str(self.binary), '-dbpath', str(self.db / 'routinedatabase'),
             '-dir', str(work / 'treedir'), '-don', 'Viridiplantae', '-opt', 'Metazoa', '-ign', 'Out',
             '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '1', '-mrn', '0', '-mdn', '0',
             '--root-method', 'outgroup', '--root-outgroup', str(og)],
            check=True, capture_output=True, text=True,
        )
        info_p = work / 'HGT_global.info.txt'
        nat_p = work / 'HGT_global.info.txt.native.tsv'
        nat_rows = list(csv.reader(io.StringIO(nat_p.read_text()), delimiter='\t'))
        hdr = nat_rows[0]
        base_row = list(nat_rows[1])
        unres_twin = list(base_row)
        unres_twin[hdr.index('DirectionStatus')] = 'unresolved'
        unres_twin[hdr.index('DirectionPreference')] = 'unresolved'
        unres_twin[hdr.index('DirectionScore')] = 'NA'
        unres_twin[hdr.index('PartnerMembersJSON')] = json.dumps(['Extra_Alga_Leaf@@2769'])

        # Put unresolved twin FIRST, resolved second -> must still select resolved & union Extra_Alga_Leaf!
        info_p.write_text('#GeneName\trole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMMSH_OUT\tMMSH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n'
                          + '\t'.join(unres_twin[:12]) + '\n' + '\t'.join(base_row[:12]) + '\n')
        nat_p.write_text('\t'.join(hdr) + '\n' + '\t'.join(unres_twin) + '\n' + '\t'.join(base_row) + '\n')

        self.assertTrue(ingest_native_info(info_p, work, dbpath=self.db))
        with (work / 'HGT_direction_info.tsv').open() as f:
            audit_rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(audit_rows[0]['DirectionPreference'], 'asReceptor')
        self.assertEqual(audit_rows[0]['DirectionStatus'], 'conditional')
        self.assertEqual(audit_rows[0]['CandidateDirectionConflict'], 'no')
        self.assertIn('Extra_Alga_Leaf@@2769', json.loads(audit_rows[0]['PartnerMembersJSON']))

    def test_3_same_core_key_opposite_directions_scrubbed_to_unresolved_with_conflict_audit(self):
        work = self._prepare_metazoa_fixture('opp_conflict')
        og = work.parent / 'outgroup.txt'
        og.write_text('Out--o2@@401\n')
        subprocess.run(
            [str(self.binary), '-dbpath', str(self.db / 'routinedatabase'),
             '-dir', str(work / 'treedir'), '-don', 'Viridiplantae', '-opt', 'Metazoa', '-ign', 'Out',
             '-cut', '70', '-ssn', '1', '-asn', '1', '-ogs', '1', '-mrn', '0', '-mdn', '0',
             '--root-method', 'outgroup', '--root-outgroup', str(og)],
            check=True, capture_output=True, text=True,
        )
        info_p = work / 'HGT_global.info.txt'
        nat_p = work / 'HGT_global.info.txt.native.tsv'
        nat_rows = list(csv.reader(io.StringIO(nat_p.read_text()), delimiter='\t'))
        hdr = nat_rows[0]
        rec_row = list(nat_rows[1])
        opp_twin = list(rec_row)  # identical first 12 columns -> identical core_key!
        opp_twin[hdr.index('DirectionPreference')] = 'asDonor'
        opp_twin[hdr.index('ReceptorVotes')] = '0'
        opp_twin[hdr.index('DonorVotes')] = '1'

        info_p.write_text('#GeneName\trole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMMSH_OUT\tMMSH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n'
                          + '\t'.join(rec_row[:12]) + '\n' + '\t'.join(opp_twin[:12]) + '\n')
        nat_p.write_text('\t'.join(hdr) + '\n' + '\t'.join(rec_row) + '\n' + '\t'.join(opp_twin) + '\n')

        self.assertTrue(ingest_native_info(info_p, work, dbpath=self.db))
        # Both rows in HGT_global.info.txt must be scrubbed to unresolved
        for row in list(csv.reader(io.StringIO(info_p.read_text()), delimiter='\t'))[1:]:
            self.assertEqual(row[1], 'unresolved')
            self.assertEqual(row[2:6], ['NA', 'NA', 'NA', 'NA'])

        self.assertTrue((work / 'HGT_direction_conflicts.tsv').is_file())
        self.assertIn('conflicting_candidate_directions', (work / 'HGT_direction_conflicts.tsv').read_text())

        self.infer._add_annotations_swissprot(str(work), str(self.db), threads=1)
        self.infer.run_hgt_filter(str(work), str(work), dbpath=str(self.db), nofilter=True, singleseq=True)
        final_p = work / 'HGT_final_info.txt'
        with final_p.open() as f:
            f_rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(len(f_rows), 1)
        self.assertEqual(f_rows[0]['Role'], 'unresolved')
        self.assertEqual(f_rows[0]['DirectionReason'], 'conflicting_candidate_directions')
        self.assertEqual(f_rows[0]['CandidateDirectionConflict'], 'yes')
        self.assertEqual(f_rows[0]['DirectionScore'], 'NA')
        before = final_p.read_text()
        append_direction_columns(final_p, work)
        self.assertEqual(final_p.read_text(), before)

    def test_4_batch_swissprot_annotation_runs_diamond_once_for_duplicate_rows(self):
        import gzip
        work = self._prepare_metazoa_fixture('batch_sp')
        sp_dir = self.db / 'routinedatabase/uniprot'
        sp_dir.mkdir(parents=True, exist_ok=True)
        with gzip.open(sp_dir / 'sp_annotation.tsv.gz', 'wt') as gz:
            gz.write('P12345\tGO:0001\tIPR001\tPTHR1\tPF001\tSSF1\tK001\tCOG1\n')
        (sp_dir / 'uniprot_sprot.dmnd').write_bytes(b'DMND')

        q_long = 'Opisthokonta.Metazoa--Cnidaria--Hydra_vulgaris.q1@@6087'
        hdr = '#GeneName\trole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMMSH_OUT\tMMSH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n'
        rows = [
            f'{q_long}\tasReceptor\tViridiplantae\t1000\tMetazoa\t700\tv1\tm2\t60(95)\t80(95)\t2.0(95)\t{nl}\n'
            for nl in (1, 1, 2, 2, 3)
        ]
        (work / 'HGT_global.info.txt').write_text(hdr + ''.join(rows))

        calls = []

        def _fake_diamond_run(cmd, **_kw):
            calls.append(cmd)
            return subprocess.CompletedProcess(cmd, 0, stdout='q0\tsp|P12345|TEST_HUMAN\t1e-40\n', stderr='')

        with patch.object(self.infer, 'find_tool', return_value='/fake/diamond'), \
             patch.object(self.infer.subprocess, 'run', side_effect=_fake_diamond_run):
            self.infer._add_annotations_swissprot(str(work), str(self.db), threads=4)

        self.assertEqual(len(calls), 1, 'Expected single batched DIAMOND call across 5 rows!')
        anno_lines = (work / 'HGT_global.info.annotation.txt').read_text().splitlines()
        self.assertEqual(len(anno_lines), 6)  # header + 5 rows
        for ln in anno_lines[1:]:
            cols = ln.split('\t')
            self.assertEqual(len(cols), 21)
            self.assertEqual(cols[12:], ['NA', 'COG1', 'PTHR1', 'SSF1', 'IPR001', 'GO:0001', 'K001', 'PF001', 'NA'])


if __name__ == '__main__':
    unittest.main(verbosity=2)
