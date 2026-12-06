"""Regression tests for dev19.8.2 filesdir/*_2refseq_merged bare EX ID backfill & shard context:
1. End-to-end real compiled nestedin13c + sharded `family_flow` `--step 2 --case 2` on a legacy
   dev19.1-style workspace where `.treefile` has 0 bare leaves (all 3-term labels) while
   `filesdir/<nid>_2refseq_merged` contains both unmapped EX tree-donor hits (`>n_88888@@562`)
   AND off-tree pooled EX hits (`>n_99999@@562`, `>n_99998@@562`):
   - Global prepare backfills all bare `n_\\d+@@\\d+` IDs into `Database_sequences_id.txt` once;
   - Shard workers perform 0 `_2refseq_merged` scans (idempotent `.bare_nid_backfill.json`) and
     symlink `blastdir` alongside `Database_sequences_id.txt`, `Query_sequences_id.txt`, `filesdir`;
   - `nestedin13c` donor logs contain strictly 0 `no seq-id mapping` / `no e-value` / `no score` warnings;
   - `AI(CHE)` and `hU(CHS)` are exact finite numbers passing `HGT_metric_filter.tsv` into non-empty
     `HGT_final_info.txt`.
2. Unprepared direct Step 3 shards (`caller_steps` / `inferHGT` without `family_flow` prepare)
   coordinate via `.bare_nid_backfill.lock` so `filesdir/*_2refseq_merged` is scanned once.
3. Forward fix in `blocks/buildtree` (`-round2-db` mode) registers off-tree `_2refseq_merged`
   bare `n_\\d+@@\\d+` hits in `short2long.tsv`.
4. Bounded parallel streaming (`threads=1` vs `threads=8`) across `filesdir/*_2refseq_merged` is
   byte-for-byte identical and performs zero `Database_sequences_id.txt` I/O when clean.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import contextlib
import csv
import hashlib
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

from test_hgt_direction import load_block, write_taxonomy  # noqa: E402
import caller_steps as cs  # noqa: E402
import family_flow as flow  # noqa: E402
from lib.hgt_direction import Taxonomy  # noqa: E402
import tree_labels as tl  # noqa: E402


def _plant_bacteria_taxonomy():
    parent = {
        '1': '1',
        '2759': '1',       # Eukaryota (superkingdom)
        '33090': '2759',   # Viridiplantae (kingdom)
        '3041': '33090',   # Chlorophyta (phylum)
        '3052': '3041',    # Chlamydomonadaceae (family)
        '3055': '3052',    # Chlamydomonas reinhardtii (query species)
        '3056': '3052',    # Volvox carteri (sister recipient species)
        '3702': '3041',    # Chlorophyta out-of-family ingroup reference (matches acmp=len-1=Chlorophyta!)
        '2': '1',          # Bacteria (superkingdom)
        '1224': '2',       # Pseudomonadota (phylum)
        '543': '1224',     # Enterobacteriaceae (family)
        '562': '543',      # Escherichia coli (EX bare donor 1)
        '573': '543',      # Klebsiella pneumoniae (EX donor 2)
        '1239': '2',       # Bacillota (phylum)
        '1280': '1239',    # Staphylococcus aureus (off-tree EX hit)
        '2157': '1',       # Archaea (superkingdom, external outgroup)
        '28890': '2157',   # Euryarchaeota (phylum)
        '401': '28890',    # OutSpecies (species)
    }
    rank = {
        '1': 'no rank',
        '2759': 'superkingdom',
        '33090': 'kingdom',
        '3041': 'phylum',
        '3052': 'family',
        '3055': 'species',
        '3056': 'species',
        '35493': 'phylum',
        '3702': 'species',
        '2': 'superkingdom',
        '1224': 'phylum',
        '543': 'family',
        '562': 'species',
        '573': 'species',
        '1239': 'phylum',
        '1280': 'species',
        '2157': 'superkingdom',
        '28890': 'phylum',
        '401': 'species',
    }
    names = {
        '1': 'root',
        '2759': 'Eukaryota',
        '33090': 'Viridiplantae',
        '3041': 'Chlorophyta',
        '3052': 'Chlamydomonadaceae',
        '3055': 'Chlamydomonas reinhardtii',
        '3056': 'Volvox carteri',
        '35493': 'Streptophyta',
        '3702': 'Arabidopsis thaliana',
        '2': 'Bacteria',
        '1224': 'Pseudomonadota',
        '543': 'Enterobacteriaceae',
        '562': 'Escherichia coli',
        '573': 'Klebsiella pneumoniae',
        '1239': 'Bacillota',
        '1280': 'Staphylococcus aureus',
        '2157': 'Archaea',
        '28890': 'Euryarchaeota',
        '401': 'OutSpecies',
    }
    return Taxonomy(parent, rank, names, merged={})


class MergedBlastBareIdFixTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.infer = load_block('inferHGT')
        cls.bt = load_block('buildtree')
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
        write_taxonomy(self.db, _plant_bacteria_taxonomy())
        rdb = self.db / 'routinedatabase'
        (rdb / 'TimeLine.txt').write_text('x\tx\t2\t3000\nx\tx\t33090\t1000\n')
        (rdb / 'taxonomy').symlink_to(rdb / 'taxdump')

    def test_1_sharded_step2_case2_merged_blast_bare_ex_hits_zero_warn_and_finite_metrics(self):
        """End-to-end `--step 2 --case 2` with `.treefile` having 0 bare leaves while
        `filesdir/<nid>_2refseq_merged` has both unmapped EX donor (`>n_88888@@562`) and
        off-tree EX hits (`>n_99999@@562`, `>n_99998@@1280`).
        """
        wroot = self.base / 'arch_legacy_s2'
        state = wroot / '.hgtstart6'
        prep = state / 'prepared'
        (prep / 'filesdir').mkdir(parents=True)
        (prep / 'blastdir').mkdir(parents=True)
        (prep / 'groups').mkdir(parents=True)
        (prep / 'blastdir/marker.txt').write_text('blastdir_present\n')

        faa = self.base / 'plant.faa'
        fna = self.base / 'plant.fna'
        gff = self.base / 'plant.gff3'
        prot_seq = 'M' + 'A' * 45
        # 6 genes on c1: g1(flank), g2(HGT1), g3(flank), g4(flank), g5(HGT2), g6(flank/CORE)
        faa.write_text(''.join(f'>g{i}\n{prot_seq}\n' for i in range(1, 7)))
        fna.write_text('>c1\n' + ('ATG' + 'GCT' * 45 + 'TAA') * 8 + '\n')
        gff.write_text('\n'.join(
            f'c1\t.\tgene\t{i*150+1}\t{i*150+140}\t.\t+\t.\tID=gene{i}\n'
            f'c1\t.\tmRNA\t{i*150+1}\t{i*150+140}\t.\t+\t.\tID=mrna{i};Parent=gene{i}\n'
            f'c1\t.\tCDS\t{i*150+1}\t{i*150+140}\t.\t+\t0\tID=cds{i};Parent=mrna{i};protein_id=g{i}'
            for i in range(1, 7)
        ) + '\n')
        # Mark flanking neighbors g1, g3, g4, g6 as CORE + host-supported in QID & filesdir so full filter (nofilter=False) passes!
        (prep / 'COREids.txt').write_text('g1\ng3\ng4\ng6\n')
        (prep / '.hgtstart_step0.json').write_text('{"flank_locus_policy":"coding-v1"}\n')
        target_qid_rows = [
            ['n__2@@3055', 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.g2@@3055', 'g2',
             str(faa), 'g2', 'SINGLEGENOME', 'HOG:0', 'NA', 'NA', 'TARGET'],
            ['n__5@@3055', 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.g5@@3055', 'g5',
             str(faa), 'g5', 'SINGLEGENOME', 'HOG:1', 'NA', 'NA', 'TARGET'],
        ]
        flk_qid_rows = []
        for fi in (1, 3, 4, 6):
            fnid = f'n__{fi}@@3055'
            flk_qid_rows.append([
                fnid, f'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.g{fi}@@3055', f'g{fi}',
                str(faa), f'g{fi}', 'SINGLEGENOME', f'FLK:{fi}', 'NA', 'NA', 'FLANKING',
            ])
            (prep / 'filesdir' / f'{fnid}_2refseq_merged').write_text(
                '>n__3056@@3056\n Score = 210 bits (100),  Expect = 1e-80,\n'
            )
        qid_rows = target_qid_rows + flk_qid_rows
        cs.write_qid(str(prep / 'Query_sequences_id.txt'), qid_rows)
        for r in qid_rows:
            (prep / 'filesdir' / r[0]).write_text(f'>{r[0]}\n{prot_seq}\n')

        #Notice: `.treefile` ALREADY has 3-term rendered leaf labels (0 bare leaves!), including
        # `Bacteria--Pseudomonadota--Escherichia_coli.n_88888@@562` on the tree, while scope
        # `Database_sequences_id.txt` is MISSING `n_88888@@562` AND off-tree `n_99999@@562`, `n_99998@@1280`!
        ecoli_on_tree = 'Bacteria--Pseudomonadota--Escherichia_coli.n_88888@@562'
        kleb_on_tree = 'Bacteria--Pseudomonadota--Klebsiella_pneumoniae.k1@@573'
        volvox_sis = 'Viridiplantae--Chlorophyta--Volvox_carteri.v2@@3056'
        arab_in = 'Viridiplantae--Chlorophyta--Arabidopsis_thaliana.at1@@3702'
        out_leaf = 'Out--o2@@401'

        families = [('HOG:0', ['n__2@@3055']), ('HOG:1', ['n__5@@3055'])]
        for gid, (_h, members) in enumerate(families):
            fdir = state / 'families' / str(gid)
            (fdir / 'filesdir').mkdir(parents=True)
            (fdir / 'treedir').mkdir(parents=True)
            (fdir / 'groups').mkdir(parents=True)
            local_rows = [r for r in qid_rows if r[0] in members]
            cs.write_qid(str(fdir / 'Query_sequences_id.txt'), local_rows)
            r = local_rows[0]
            rel_m = f'filesdir/{r[0]}_2refseq_merged'
            # Includes on-tree bare EX `n_88888@@562` + off-tree bare EX `n_99999@@562` & `n_99998@@1280`!
            (fdir / rel_m).write_text(
                '>n_88888@@562\n Score = 145 bits (100),  Expect = 1e-65,\n'
                '>n__573@@573\n Score = 135 bits (100),  Expect = 1e-60,\n'
                '>n_99999@@562\n Score = 125 bits (100),  Expect = 1e-55,\n'
                '>n_99998@@1280\n Score = 115 bits (100),  Expect = 1e-50,\n'
                '>n__3056@@3056\n Score = 95 bits (100),  Expect = 1e-35,\n'
                '>n__3702@@3702\n Score = 45 bits (100),  Expect = 1e-10,\n'
            )
            rel_t = f'treedir/{r[1]}.treefile'
            (fdir / rel_t).write_text(
                f'({out_leaf}:1.0,({arab_in}:0.8,'
                f'({kleb_on_tree}:0.2,({ecoli_on_tree}:0.15,({r[1]}:0.1,{volvox_sis}:0.1)96:0.25)96:0.25)95:0.35)95:0.4);\n'
            )
            (fdir / 'groups/groups.tsv').write_text(f'0\t{r[0]}\t{r[0]}\t0\n')
            # Deliberately omit n_88888@@562, n_99999@@562, n_99998@@1280 from Step 1 Database_sequences_id.txt!
            (fdir / 'Database_sequences_id.txt').write_text(
                f'n__573@@573\t{kleb_on_tree}\n'
                f'n__3056@@3056\t{volvox_sis}\n'
                f'n__3702@@3702\t{arab_in}\n'
                f'n__401@@401\t{out_leaf}\n'
            )
            (fdir / 'outputs.json').write_text(json.dumps({'outputs': [rel_m, rel_t]}))

        flow.atomic(flow.receipt(wroot, 0), 'DONE\n')
        flow.atomic(flow.receipt(wroot, 1, 1), 'DONE\n')
        flow.atomic(flow.receipt(wroot, 1, 2), 'DONE\n')

        og_file = self.base / 'outgroup.txt'
        og_file.write_text(f'{out_leaf}\n')

        def _make_args(step='2', case=2, case_id=0, step2_part=None):
            ns = SimpleNamespace(
                workdir=str(wroot), db=str(self.db), fl=str(faa), id='3055',
                gnm=str(fna), gff3=str(gff), gtf=None, gff=None,
                qid_file=str(wroot / 'Query_sequences_id.txt'),
                groups_tsv=str(wroot / 'groups/groups.tsv'),
                target_resolved='', singleseq_mode=False, nofilter=False,
                donor='Bacteria', optional='Viridiplantae', cutoff=70.0, ignore='Out',
                root_method='outgroup', root_outgroup=str(og_file), root_window=0.05,
                gtdb_tip_taxa=None, timetree_dir=None,
                direction_outgroup_assist=False, direction_local_dtl=False,
                ssnode=1, asnode=1, outgroupsize=1, minimalReceptorNumber=0, minimalDonorNumber=0,
                minAI=20.0, minHU=40.0, minHBL=0.1, minCH=80.0, taxonresolution=3, flank_n=1,
                fat=False, th=2, pj=1, sst='diamond', clust='hog',
                tt=None, py=100, cs=50, sf=10, timehgt=False, force=False,
                savestoragespace=False, finalize=False, resume=False, quiet=False,
                max_active_cases=None, node_scratch=False,
                case=case, case_id=case_id, step=step,
            )
            if step2_part is not None:
                ns.step2_part = step2_part
            return ns

        manifest_data = {
            'schema': 6, 'representative_scans': True, 'representative_round1': True,
            'config': flow.config(_make_args(), 'singlegenome'),
            'families': families, 'cases': [[0], [1]],
            'requested': 2, 'case_n': 2, 'max_active_cases': 2, 'node_scratch': False,
        }
        (wroot / 'case_commands').mkdir(parents=True)
        (wroot / 'case_commands/manifest.json').write_text(json.dumps(manifest_data))
        (wroot / 'case_commands/step1.commands.sh').write_text('#!/bin/sh\ncd /tmp && echo 1\ncd /tmp && echo 2\n')

        # 1) Global Step 2 prepare: must backfill n_88888@@562, n_99999@@562, n_99998@@1280 + write receipt!
        flow.run(_make_args(step='2', case=2, case_id=0, step2_part='prepare'), 'singlegenome', lambda _: None)
        dest_global = state / 'global'
        self.assertTrue((dest_global / '.bare_nid_backfill.json').is_file())
        dbid_text = (dest_global / 'Database_sequences_id.txt').read_text()
        self.assertIn(f'n_88888@@562\t{ecoli_on_tree}', dbid_text)
        self.assertIn('n_99999@@562\tBacteria--Pseudomonadota--Escherichia_coli.n_99999@@562', dbid_text)
        self.assertIn('n_99998@@1280\tBacteria--Bacillota--Staphylococcus_aureus.n_99998@@1280', dbid_text)

        # 2) Run shard workers `--step 2 --case 2 --case-id 1..2`:
        #    Spy on `_scan_bare_blast_file` to prove shard workers perform 0 `_2refseq_merged` scans!
        env_patch = dict(os.environ)
        env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')
        with patch.dict(os.environ, env_patch), \
             patch.object(tl, '_scan_bare_blast_file', side_effect=AssertionError('shard worker must NOT rescan _2refseq_merged!')):
            for cid in (1, 2):
                flow.run(_make_args(step='2', case=2, case_id=cid), 'singlegenome', lambda _: None)

        # Verify shard context symlinks (including blastdir!) AND 0 "no seq-id mapping" warnings in nestedin13 logs!
        for cid in (1, 2):
            sroot = dest_global / '.step3_shards' / f'case{cid}'
            self.assertTrue(sroot.is_dir())
            for ctx_link in ('Database_sequences_id.txt', 'Query_sequences_id.txt', 'filesdir', 'blastdir'):
                self.assertTrue((sroot / ctx_link).is_symlink(), f'Missing {ctx_link} symlink in {sroot}')
            log_files = list(sroot.glob('nestedin13.log*'))
            self.assertGreaterEqual(len(log_files), 2)  # main log + .Bacteria donor log
            for lf in log_files:
                log_txt = lf.read_text()
                self.assertNotIn('no seq-id mapping', log_txt, f'Unexpected seq-id warning in {lf}:\n{log_txt}')
                self.assertNotIn('no e-value', log_txt, f'Unexpected e-value warning in {lf}:\n{log_txt}')
                self.assertNotIn('no score', log_txt, f'Unexpected score warning in {lf}:\n{log_txt}')

        # 3) Run global merge (`--step 2 --case 2 --step2-part merge`) with strict metric & context filters!
        with patch.dict(os.environ, env_patch), \
             patch.object(cs, 'step4_codonusage'), \
             patch.object(cs, 'step4_compare'), \
             patch.object(cs, 'step4_intron'), \
             patch.object(flow, 'publish_merged_evidence'), \
             patch.object(cs, 'step5_visualization'):
            flow.run(_make_args(step='2', case=2, case_id=0, step2_part='merge'), 'singlegenome', lambda _: None)

        res_dir = wroot / 'results'
        self.assertTrue(res_dir.is_symlink())
        metric_tsv = res_dir / 'HGT_metric_filter.tsv'
        self.assertTrue(metric_tsv.is_file())
        with metric_tsv.open() as f:
            m_rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertGreaterEqual(len(m_rows), 2)
        for mr in m_rows:
            self.assertEqual(mr['status'], 'passed', mr)
            self.assertNotIn('NA', mr['AI(CHE)'], mr)
            self.assertNotIn('NA', mr['hU(CHS)'], mr)

        final_p = res_dir / 'HGT_final_info.txt'
        self.assertTrue(final_p.is_file())
        with final_p.open() as f:
            f_rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(len(f_rows), 2)
        for fr in f_rows:
            self.assertEqual(fr['Role'], 'asReceptor')
            # Exact expected metrics: out_ev=1e-65 (n_88888@@562), in_ev=1e-10 (at1@@3702) -> AI=55.0(100.0);
            # out_sc=145, in_sc=45 -> hU=100.0(100.0)
            self.assertEqual(fr['AI(CHE)'], '55.0(100.0)')
            self.assertEqual(fr['hU(CHS)'], '100.0(100.0)')

    def test_2_unprepared_direct_step3_shards_idempotent_single_scan_under_flock(self):
        """Standalone `inferHGT --case 2 --case-id 1..2` without prior `family_flow` prepare
        scans `filesdir/*_2refseq_merged` once under `.bare_nid_backfill.lock` and skips in shard 2.
        """
        work = self.base / 'direct_s3'
        (work / 'treedir').mkdir(parents=True)
        (work / 'filesdir').mkdir(parents=True)
        (work / 'blastdir').mkdir(parents=True)
        faa = self.base / 'p.faa'
        fna = self.base / 'p.fna'
        faa.write_text('>q1\n' + 'MKTW' * 15 + '\n>q2\n' + 'MKTW' * 15 + '\n')
        fna.write_text('>c1\n' + ('ATG' + 'AAA' * 59 + 'TAA') + '\n')

        ecoli_on = 'Bacteria--Pseudomonadota--Escherichia_coli.n_88888@@562'
        kleb_on = 'Bacteria--Pseudomonadota--Klebsiella_pneumoniae.k1@@573'
        volvox = 'Viridiplantae--Chlorophyta--Volvox_carteri.v2@@3056'
        arab = 'Viridiplantae--Chlorophyta--Arabidopsis_thaliana.at1@@3702'
        out_l = 'Out--o2@@401'
        og = self.base / 'og2.txt'
        og.write_text(f'{out_l}\n')

        qid_lines = []
        for idx in (1, 2):
            qlong = f'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.q{idx}@@3055'
            qid_lines.append(f'n__{idx}@@3055\t{qlong}\tq{idx}\t{faa}\tq{idx}\tSINGLEGENOME\tHOG:{idx}\tNA\tNA\tTARGET\n')
            (work / 'treedir' / f'{qlong}.treefile').write_text(
                f'({out_l}:1.0,({arab}:0.8,({kleb_on}:0.2,({ecoli_on}:0.15,({qlong}:0.1,{volvox}:0.1)96:0.25)96:0.25)95:0.35)95:0.4);\n'
            )
            (work / 'filesdir' / f'n__{idx}@@3055_2refseq_merged').write_text(
                '>n_88888@@562\n Score = 140 bits (100),  Expect = 1e-60,\n'
                '>n__573@@573\n Score = 130 bits (100),  Expect = 1e-55,\n'
                '>n_77777@@562\n Score = 120 bits (100),  Expect = 1e-50,\n'
                '>n__3702@@3702\n Score = 40 bits (100),  Expect = 1e-8,\n'
            )
        (work / 'Query_sequences_id.txt').write_text(''.join(qid_lines))
        (work / 'Database_sequences_id.txt').write_text(
            f'n__573@@573\t{kleb_on}\n'
            f'n__3056@@3056\t{volvox}\n'
            f'n__3702@@3702\t{arab}\n'
            f'n__401@@401\t{out_l}\n'
        )

        env_patch = dict(os.environ)
        env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')
        for cid in (1, 2):
            r = subprocess.run(
                [sys.executable, str(ROOT / 'blocks/inferHGT'),
                 '-dbpath', str(self.db), '-pp', str(work), '-gnm', str(fna), '-fl', str(faa),
                 '-target', 'n__1@@3055', '-don', 'Bacteria', '-opt', 'Viridiplantae',
                 '-cut', '70', '-ign', 'Out', '-ssn', '1', '-asn', '1', '-ogs', '1',
                 '-mrn', '0', '-mdn', '0', '--root-method', 'outgroup', '--root-outgroup', str(og),
                 '--case', '2', '--case-id', str(cid)],
                env=env_patch, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stderr + '\n' + r.stdout)

        # Second call to ensure_global_bare_nid_backfill must hit cached=True!
        cached_res = tl.ensure_global_bare_nid_backfill(work, str(self.db), threads=2)
        self.assertTrue(cached_res['cached'])
        for lf in (work / '.step3_shards').rglob('nestedin13.log*'):
            self.assertNotIn('no seq-id mapping', lf.read_text())

    def test_3_buildtree_round2_registers_all_off_tree_merged_blast_bare_nids_in_short2long(self):
        """Verify `blocks/buildtree` in `-round2-db` mode registers off-tree `_2refseq_merged`
        bare `n_\\d+@@\\d+` hits into `short2long.tsv` at the source.
        """
        r2_dir = self.base / 'bt_round2'
        r2_dir.mkdir(parents=True)
        q_fa = r2_dir / 'n__1@@3055'
        q_fa.write_text('>n__1@@3055 g1\n' + 'MKTW' * 20 + '\n')
        r2_faa = r2_dir / 'round2.faa'
        r2_dmnd = r2_dir / 'round2.faa.dmnd'
        r2_dmnd.write_bytes(b'DMND')
        r2_faa.write_text(
            ''.join(f'>n_{k}@@562\n' + 'MKTW' * 20 + '\n' for k in (101, 102, 103, 99999))
            + '>n_201@@1280\n' + 'MKTW' * 20 + '\n'
        )
        scandb = r2_dir / 'search_db.faa'
        scandb.write_text('')
        outdir = r2_dir / 'out'

        def _fake_diamond(_q, _db, dout, *_a, **_kw):
            # 5 hits; with -tt 3 Pick selects only 3 for the tree, leaving n_99999@@562 off-tree!
            Path(dout).write_text(
                'n__1@@3055\t80\tn_101@@562\t80\t85.0\t80\t1e-45\t150\n'
                'n__1@@3055\t80\tn_102@@562\t80\t82.0\t80\t1e-42\t145\n'
                'n__1@@3055\t80\tn_201@@1280\t80\t80.0\t80\t1e-40\t140\n'
                'n__1@@3055\t80\tn_103@@562\t80\t75.0\t80\t1e-35\t130\n'
                'n__1@@3055\t80\tn_99999@@562\t80\t60.0\t80\t1e-20\t95\n'
            )

        def _fake_align(fa, base_p, *_a):
            ids = [ln[1:].split()[0] for ln in Path(fa).read_text().splitlines() if ln.startswith('>')]
            phy = base_p + '.phy.txt'
            Path(phy).write_text(f'{len(ids)} 80\n' + ''.join(f"{i.replace('@@', '--')} {'MKTW'*20}\n" for i in ids))
            return phy

        def _fake_tree(phy, tree_out, *_a):
            ids = [ln.split()[0].replace('--', '@@') for ln in Path(phy).read_text().splitlines()[1:] if ln.strip()]
            # Build simple nested Newick over picked IDs (n_99999@@562 is NOT in ids!)
            self.assertNotIn('n_99999@@562', ids)
            cur = f'({ids[0]}:0.1,{ids[1]}:0.1)95:0.1'
            for extra in ids[2:]:
                cur = f'({extra}:0.2,{cur})95:0.1'
            Path(tree_out).write_text(cur + ';\n')
            return tree_out

        argv = [
            'buildtree', '-q', str(q_fa), '-db', str(scandb), '-o', str(outdir),
            '-round2-db', str(r2_dmnd), '-round2-faa', str(r2_faa),
            '-taxdump', str(self.db / 'routinedatabase/taxdump'),
            '-tt', '3', '-py', '2', '-cs', '2', '-sf', '2',
        ]
        with patch.object(sys, 'argv', argv), \
             patch.object(self.bt, 'resolve_engine', return_value='diamond'), \
             patch.object(self.bt, 'run_diamond', side_effect=_fake_diamond), \
             patch.object(self.bt, 'run_alignment_chain', side_effect=_fake_align), \
             patch.object(self.bt, 'run_tree', side_effect=_fake_tree), \
             contextlib.redirect_stdout(io.StringIO()):
            rc = self.bt.main()
        self.assertEqual(rc, 0)

        s2l = dict(
            ln.split('\t')
            for ln in (outdir / 'short2long.tsv').read_text().splitlines()
            if ln.strip()
        )
        # Off-tree hit n_99999@@562 MUST be registered in short2long.tsv!
        self.assertEqual(
            s2l.get('n_99999@@562'),
            'Bacteria--Pseudomonadota--Escherichia_coli.n_99999@@562',
        )
        self.assertEqual(
            s2l.get('n_201@@1280'),
            'Bacteria--Bacillota--Staphylococcus_aureus.n_201@@1280',
        )

    def test_4_parallel_streaming_blast_backfill_equivalence_and_zero_io_when_clean(self):
        """Verify threads=1 vs threads=8 across 80 `_2refseq_merged` files produces identical SHA256
        and performs zero `Database_sequences_id.txt` opens when no bare IDs exist.
        """
        td = self.base / 'par_td'
        fd = self.base / 'par_fd'
        td.mkdir()
        fd.mkdir()
        # 1 clean tree (0 bare leaves in treedir), 80 _2refseq_merged files in filesdir!
        (td / 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.q1@@3055.treefile').write_text(
            '(Out--o2@@401:1.0,(Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.q1@@3055:0.1,'
            'Bacteria--Pseudomonadota--Klebsiella_pneumoniae.k1@@573:0.1)95:0.2);\n'
        )
        for i in range(80):
            (fd / f'n__{i+1}@@3055_2refseq_merged').write_text(
                f'>n_{50000+i}@@562\n Score = 120 bits (100),  Expect = 1e-50,\n'
                f'>n_{60000+i}@@1280\n Score = 110 bits (100),  Expect = 1e-45,\n'
            )

        db1 = self.base / 'dbid_seq.txt'
        db8 = self.base / 'dbid_par.txt'
        db1.write_text('n__573@@573\tBacteria--Pseudomonadota--Klebsiella_pneumoniae.k1@@573\n')
        db8.write_text('n__573@@573\tBacteria--Pseudomonadota--Klebsiella_pneumoniae.k1@@573\n')

        s1 = tl.backfill_bare_tree_leaves(td, db1, str(self.db), threads=1, filesdir=fd)
        s8 = tl.backfill_bare_tree_leaves(td, db8, str(self.db), threads=8, filesdir=fd)
        self.assertEqual(s1, s8)
        self.assertEqual(s8['blast_files_scanned'], 80)
        self.assertEqual(s8['bare_nids_backfilled'], 160)
        self.assertEqual(
            hashlib.sha256(db1.read_bytes()).hexdigest(),
            hashlib.sha256(db8.read_bytes()).hexdigest(),
        )

        # Clean filesdir (only non-bare or empty headers) -> must NOT open sentinel dbid_path!
        fd_clean = self.base / 'clean_fd'
        fd_clean.mkdir()
        (fd_clean / 'n__1@@3055_2refseq_merged').write_text(
            '>Bacteria--Pseudomonadota--Klebsiella_pneumoniae.k1@@573\n Score = 120 bits (100), Expect = 1e-50\n'
        )
        sentinel = self.base / 'sentinel_dbid.txt'
        sentinel.write_text('sentinel\n')
        orig_open = Path.open

        def _guard_open(p_obj, *a, **kw):
            if Path(p_obj).resolve() == sentinel.resolve():
                raise AssertionError('sentinel Database_sequences_id.txt should NOT be opened when clean!')
            return orig_open(p_obj, *a, **kw)

        with patch.object(Path, 'open', _guard_open):
            sc = tl.backfill_bare_tree_leaves(td, sentinel, str(self.db), threads=8, filesdir=fd_clean)
        self.assertEqual(sc['bare_nids_backfilled'], 0)
        self.assertEqual(sc['blast_files_scanned'], 1)


if __name__ == '__main__':
    unittest.main(verbosity=2)
