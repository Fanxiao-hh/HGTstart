#!/usr/bin/env python3
"""Comprehensive regression tests for dev19.11.5:
  1. < 1 GiB SHA256-verified lossless family base + unit micro-delta codec (arbitrary order).
  2. Step 2 `merge_database_ids` exact SHA256 equivalence across <64 and >=64 mixed scopes + O(1) inode skip.
  3. `tools/compact_family_id_tables.py` in-place migration with pre-hardlinked unit compatibility.
  4. Goldmine 1+2: `blocks/buildhog` single merged DIAMOND index + `--reuse-pool-cache` exact & incremental
     reuse + `blocks/buildtree` exact Karlin-Altschul residue-scaled `search_multi_subdb`.
  5. Goldmine 3+4 + #428: `scan_case` batch `viruses.hmm` hmmscan + `_copytree_preserve_hardlinks` +
     mid-family `units/0..k` hot-resume without re-running completed units.
  6. #425 Native Incremental Prefilter Re-tuning (`-phu 30` -> `-phu 0 --resume` -> `-phu 30` -> `-prefilter off`):
     zero ConfigMismatch error, 0 built trees rebuilt (`st_mtime_ns` preserved), exact delta trees built.
"""
from argparse import Namespace
import contextlib
import hashlib
from importlib.machinery import SourceFileLoader
import io
import json
import os
from pathlib import Path
import random
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
sys.path.insert(0, str(ROOT / 'tools'))

import caller_steps as cs
import early_prefilter
import family_flow as flow
import family_id_store as fis
import compact_family_id_tables as compactor


def _sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _load_block(mod_name: str, rel_path: str):
    p = str(ROOT / rel_path)
    return SourceFileLoader(mod_name, p).load_module()


class TestGiantFamilyPoolAndDeltaDev19115(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_1_lossless_sha256_delta_codec_and_sub_1gib_projection(self):
        fam_root = self.base / 'families/9'
        base_lines = [
            f'n_{i}@@{100 + (i % 50)}\tBacteria--Pseudomonadota--Sp_{i}\tfunc_{i % 20}\tHOG:D0001\n'.encode()
            for i in range(5000)
        ]
        u0_raw = b''.join(base_lines)

        # Unit 0: exact seed, dbseq == primary
        u0_dir = fam_root / 'units/0'
        u0_dir.mkdir(parents=True)
        (u0_dir / 'primary.tsv').write_bytes(u0_raw)
        (u0_dir / 'Database_sequences_id.txt').write_bytes(u0_raw)
        st0 = fis.publish_unit_id_tables(fam_root, u0_dir, u0_dir / 'primary.tsv', u0_dir / 'Database_sequences_id.txt')
        self.assertFalse((u0_dir / 'primary.tsv').exists())
        self.assertTrue((u0_dir / fis.UNIT_DELTA_NAME).is_file())
        self.assertLess(st0['delta_bytes'], 512)
        self.assertEqual(_sha256_bytes(fis.read_scope_table_bytes(u0_dir, 'primary.tsv')), _sha256_bytes(u0_raw))
        self.assertEqual(_sha256_bytes(fis.read_scope_table_bytes(u0_dir, 'Database_sequences_id.txt')), _sha256_bytes(u0_raw))

        # Unit 1: realistic giant unit (99.8% shared, 10 excluded, 3 added, plus s2l tail in Database_sequences_id.txt)
        u1_prim_lines = base_lines[:1200] + base_lines[1210:] + [
            b'n_999901@@562\tBacteria--Pseudomonadota--Escherichia_coli\thyp\tNA\n',
            b'n_999902@@562\tBacteria--Pseudomonadota--Escherichia_coli\thyp\tNA\n',
            b'n_999903@@562\tBacteria--Pseudomonadota--Escherichia_coli\thyp\tNA\n',
        ]
        u1_prim = b''.join(u1_prim_lines)
        u1_dbseq = u1_prim + b'n_ex_88@@1234\tBacteria--Bacillota--Bacillus_subtilis\tNA\tN/A\n'
        u1_dir = fam_root / 'units/1'
        u1_dir.mkdir(parents=True)
        (u1_dir / 'primary.tsv').write_bytes(u1_prim)
        (u1_dir / 'Database_sequences_id.txt').write_bytes(u1_dbseq)
        st1 = fis.publish_unit_id_tables(fam_root, u1_dir, u1_dir / 'primary.tsv', u1_dir / 'Database_sequences_id.txt')
        self.assertEqual(fis.read_scope_table_bytes(u1_dir, 'primary.tsv'), u1_prim)
        self.assertEqual(fis.read_scope_table_bytes(u1_dir, 'Database_sequences_id.txt'), u1_dbseq)
        # 100,000 units * st1['delta_bytes'] + 11 * 35 MiB must stay strictly < 1 GiB!
        projected_total = 100_000 * st1['delta_bytes'] + 11 * (35 * 1024 * 1024)
        self.assertLess(projected_total, 1024 ** 3)

        # Unit 2: deliberately permuted / unsorted line order (`inversions > 0`) + non-prefix dbseq
        rng = random.Random(7)
        perm_blocks = [base_lines[3000:3500], base_lines[100:400], [b'n_custom@@9\tArchaea--Euryarchaeota--X\tf\tH\n'], base_lines[4200:4500]]
        rng.shuffle(perm_blocks)
        u2_prim = b''.join(ln for blk in perm_blocks for ln in blk)
        u2_dbseq = b'n_head@@7\tEukaryota--Fungi--Y\tNA\tN/A\n' + u2_prim
        u2_dir = fam_root / 'units/2'
        u2_dir.mkdir(parents=True)
        (u2_dir / 'primary.tsv').write_bytes(u2_prim)
        (u2_dir / 'Database_sequences_id.txt').write_bytes(u2_dbseq)
        fis.publish_unit_id_tables(fam_root, u2_dir, u2_dir / 'primary.tsv', u2_dir / 'Database_sequences_id.txt')
        self.assertEqual(_sha256_bytes(fis.read_scope_table_bytes(u2_dir, 'primary.tsv')), _sha256_bytes(u2_prim))
        self.assertEqual(_sha256_bytes(fis.read_scope_table_bytes(u2_dir, 'Database_sequences_id.txt')), _sha256_bytes(u2_dbseq))

    def test_2_merge_database_ids_exact_sha256_single_and_multithread(self):
        plain_root = self.base / 'plain'
        delta_root = self.base / 'delta'
        plain_scopes = []
        delta_scopes = []

        # 70 scopes (>= 64 triggers multi-threaded pool.map path): 50 delta units + 20 regular single-inode families
        fam_delta = delta_root / 'families/0'
        fam_plain = plain_root / 'families/0'
        shared = [f'n_{i}@@10\tBacteria--Phylum--Sp_{i}\tf\tHOG:1\n' for i in range(300)]
        for u in range(50):
            ps = fam_plain / 'units' / str(u)
            ds = fam_delta / 'units' / str(u)
            ps.mkdir(parents=True)
            ds.mkdir(parents=True)
            p_txt = ''.join(shared[:290] + [f'n_u{u}@@11\tBacteria--Phylum--U_{u}\tf\tHOG:1\n'])
            d_txt = p_txt + (f'n_s2l_{u}@@12\tArchaea--Phylum--A_{u}\tNA\tN/A\n' if u % 7 == 0 else '')
            (ps / 'primary.tsv').write_text(p_txt)
            (ps / 'Database_sequences_id.txt').write_text(d_txt)
            (ds / 'primary.tsv').write_text(p_txt)
            (ds / 'Database_sequences_id.txt').write_text(d_txt)
            fis.publish_unit_id_tables(fam_delta, ds, ds / 'primary.tsv', ds / 'Database_sequences_id.txt')
            plain_scopes.append(str(ps))
            delta_scopes.append(str(ds))

        for g in range(1, 21):
            ps = plain_root / 'families' / str(g)
            ds = delta_root / 'families' / str(g)
            ps.mkdir(parents=True)
            ds.mkdir(parents=True)
            p_txt = f'n_reg_{g}@@20\tBacteria--Firmicutes--R_{g}\tf\tHOG:{g}\n'
            (ps / 'primary.tsv').write_text(p_txt)
            (ps / 'Database_sequences_id.txt').write_text(p_txt)
            (ds / 'primary.tsv').write_text(p_txt)
            os.link(ds / 'primary.tsv', ds / 'Database_sequences_id.txt')
            plain_scopes.append(str(ps))
            delta_scopes.append(str(ds))

        out_plain = self.base / 'merged_plain.txt'
        out_delta_st = self.base / 'merged_delta_st.txt'
        out_delta_mt = self.base / 'merged_delta_mt.txt'
        flow.merge_database_ids(plain_scopes, out_plain, threads=1)
        flow.merge_database_ids(delta_scopes, out_delta_st, threads=1)
        flow.merge_database_ids(delta_scopes, out_delta_mt, threads=4)
        self.assertEqual(_sha256_bytes(out_plain.read_bytes()), _sha256_bytes(out_delta_st.read_bytes()))
        self.assertEqual(_sha256_bytes(out_plain.read_bytes()), _sha256_bytes(out_delta_mt.read_bytes()))

    def test_3_compact_family_id_tables_cli_migrates_plaintext_and_prehardlinked_units(self):
        workdir = self.base / 'work'
        fams = workdir / '.hgtstart6/families'
        # Multi-unit family 5 with 6 completed units (some pre-hardlinked like job 1785509, some dual-inode)
        base_txt = ''.join(f'n_{i}@@2\tBacteria--Test--S_{i}\tf\tHOG:5\n' for i in range(800))
        orig_shas = {}
        for u in range(6):
            ud = fams / '5/units' / str(u)
            ud.mkdir(parents=True)
            p_b = (base_txt + f'n_extra_{u}@@2\tBacteria--Test--E_{u}\tf\tHOG:5\n').encode()
            d_b = p_b if u % 2 == 0 else (p_b + f'n_tail_{u}@@3\tBacteria--Test--T_{u}\tNA\tN/A\n'.encode())
            (ud / 'primary.tsv').write_bytes(p_b)
            if u % 2 == 0:
                os.link(ud / 'primary.tsv', ud / 'Database_sequences_id.txt')
            else:
                (ud / 'Database_sequences_id.txt').write_bytes(d_b)
            (ud / 'outputs.json').write_text('{"outputs":[],"subgroups":1}')
            orig_shas[u] = (_sha256_bytes(p_b), _sha256_bytes(d_b))

        # Regular family 6 with dual-inode tables
        r6 = fams / '6'
        r6.mkdir(parents=True)
        (r6 / 'primary.tsv').write_bytes(base_txt.encode())
        (r6 / 'Database_sequences_id.txt').write_bytes(base_txt.encode())
        (r6 / 'outputs.json').write_text('{"outputs":[],"subgroups":1}')

        rc = compactor.main(['--workdir', str(workdir), '--threads', '2'])
        self.assertEqual(rc, 0)
        self.assertTrue((fams / '5/shared_id_base.gz').is_file())
        for u in range(6):
            ud = fams / '5/units' / str(u)
            self.assertFalse((ud / 'primary.tsv').exists())
            self.assertTrue((ud / fis.UNIT_DELTA_NAME).is_file())
            self.assertEqual(_sha256_bytes(fis.read_scope_table_bytes(ud, 'primary.tsv')), orig_shas[u][0])
            self.assertEqual(_sha256_bytes(fis.read_scope_table_bytes(ud, 'Database_sequences_id.txt')), orig_shas[u][1])
        self.assertEqual((r6 / 'primary.tsv').stat().st_ino, (r6 / 'Database_sequences_id.txt').stat().st_ino)

    def test_4_goldmine1_and_2_buildhog_merged_diamond_pool_cache_and_residue_scaled_buildtree(self):
        bh_mod = _load_block('bh_dev19115', 'blocks/buildhog')
        bt_mod = _load_block('bt_dev19115', 'blocks/buildtree')

        db = self.base / 'dual_db'
        (db / 'routinedatabase/pfam').mkdir(parents=True)
        (db / 'routinedatabase/pfam/Pfam.hmm').write_text('HMMER3/f\n')
        for bi, (bname, pf_list) in enumerate([('Bacteria--Pseudomonadota', ['PF00005.1--ABC_tran', 'PF00072.1--Resp_reg']),
                                               ('Bacteria--Bacillota', ['PF00005.1--ABC_tran']),
                                               ('Archaea--Euryarchaeota', ['PF08402.1--TOBE_2'])], 1):
            pdir = db / 'subdb' / bname / 'pfam'
            pdir.mkdir(parents=True)
            for pi, pf in enumerate(pf_list, 1):
                seq = 'M' + ('ACDEFGHIKLMNPQRSTVWY' * 4)
                nid_k = f'n_{bi * 10 + pi}@@100'
                (pdir / (pf + '.fasta')).write_text(f'>{nid_k}\n{seq}\n')
                (pdir / (pf + '.annot')).write_text(f'{nid_k}\t{bname}--Sp1\tfunc\tHOG:1\n')

        cache_dir = self.base / 'pool_cache'
        q_faa = self.base / 'q.faa'
        q_faa.write_text('>q1@@100\n' + 'M' + ('ACDEFGHIKLMNPQRSTVWY' * 4) + '\n')

        makedb_calls = []

        def _fake_makedb(jobs, threads, sst='diamond'):
            makedb_calls.append(list(jobs))
            for j in jobs:
                Path(j + '.dmnd').write_text('DMND')

        tbl_pf5 = 'ABC_tran PF00005.1 q1@@100 - 1e-20 80.0 0.0 1e-20 79.0 0.0\n'
        tbl_pf8 = 'TOBE_2 PF08402.1 q1@@100 - 1e-15 65.0 0.0 1e-15 64.0 0.0\n'

        # Run 1: PF00005 -> builds merged_subdb.json with ONE makedb_parallel([search_db.faa]) call!
        out1 = self.base / 'g_u0'
        out1.mkdir()
        (out1 / 'groups.tsv').write_text('0\tq1@@100\tq1@@100\n')
        (out1 / 'hmmscan.tblout').write_text(tbl_pf5)
        with patch.object(bh_mod, 'makedb_parallel', side_effect=_fake_makedb), \
             patch.object(sys, 'argv', [
                 'buildhog', '-q', str(q_faa), '-hog', '__nohog__', '-db', str(db),
                 '-o', str(out1), '-th', '2', '-sst', 'diamond', '--skip-hmmscan',
                 '--reuse-pool-cache', str(cache_dir),
             ]), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(bh_mod.main(), 0)
        self.assertEqual(len(makedb_calls), 1)
        self.assertEqual(len(makedb_calls[0]), 1)  # 1 merged search_db.faa instead of N buckets!
        self.assertTrue((out1 / 'subdb/merged_subdb.json').is_file())

        # Run 2: exact same PF00005 -> 0 makedb calls (0.002s symlink hit!)
        out2 = self.base / 'g_u1'
        out2.mkdir()
        (out2 / 'groups.tsv').write_text('0\tq1@@100\tq1@@100\n')
        (out2 / 'hmmscan.tblout').write_text(tbl_pf5)
        with patch.object(bh_mod, 'makedb_parallel', side_effect=_fake_makedb), \
             patch.object(sys, 'argv', [
                 'buildhog', '-q', str(q_faa), '-hog', '__nohog__', '-db', str(db),
                 '-o', str(out2), '-th', '2', '-sst', 'diamond', '--skip-hmmscan',
                 '--reuse-pool-cache', str(cache_dir),
             ]), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(bh_mod.main(), 0)
        self.assertEqual(len(makedb_calls), 1)  # Still 1!
        self.assertEqual((out1 / 'Database_sequences_id.txt').read_bytes(),
                         (out2 / 'Database_sequences_id.txt').read_bytes())

        # Run 3: PF00005 + PF08402 -> incremental bucket reuse (reuses unchanged Pseudomonadota & Bacillota, rebuilds only Euryarchaeota!)
        out3 = self.base / 'g_u2'
        out3.mkdir()
        (out3 / 'groups.tsv').write_text('0\tq1@@100\tq1@@100\n')
        (out3 / 'hmmscan.tblout').write_text(tbl_pf5 + tbl_pf8)
        buf = io.StringIO()
        with patch.object(bh_mod, 'makedb_parallel', side_effect=_fake_makedb), \
             patch.object(sys, 'argv', [
                 'buildhog', '-q', str(q_faa), '-hog', '__nohog__', '-db', str(db),
                 '-o', str(out3), '-th', '2', '-sst', 'diamond', '--skip-hmmscan',
                 '--reuse-pool-cache', str(cache_dir),
             ]), contextlib.redirect_stdout(buf):
            self.assertEqual(bh_mod.main(), 0)
        self.assertIn('incremental pool reuse: 2 buckets reused, 1 buckets rebuilt', buf.getvalue())

        # Verify buildtree.search_multi_subdb exact E-value scaling from precomputed merged TSV
        pre_tsv = self.base / 'pre_merged.tsv'
        # Total letters in out3 = 3 buckets * 81 aa = 243 aa; each bucket has 81 aa (ratio = 1/3)
        # Hit 1: ev_merged = 1.5e-5 -> ev_bucket = 5.00e-06 <= 1e-5 (KEPT!)
        # Hit 2: ev_merged = 6.0e-5 -> ev_bucket = 2.00e-05 > 1e-5 (FILTERED OUT!)
        pre_tsv.write_text(
            'q1@@100\t81\tn_21@@100\t81\t95.0\t81\t1.50e-05\t120.5\n'
            'q1@@100\t81\tn_31@@100\t81\t40.0\t81\t6.00e-05\t35.0\n'
        )
        info_lines, nid2b = bt_mod.search_multi_subdb(
            str(q_faa), str(out3 / 'subdb'), str(self.base / 'bt_base'),
            'diamond', 2, 1e-5, all_hits=True, precomputed_merged_tsv=str(pre_tsv),
        )
        self.assertEqual(len(info_lines), 1)
        self.assertIn('n_21@@100', info_lines[0])
        self.assertIn('5.00e-06', info_lines[0])
        self.assertEqual(nid2b, {'n_21@@100': 'Bacteria--Bacillota'})

    def test_5_goldmine3_batch_vog_hmmscan_copytree_hardlinks_and_hot_resume(self):
        # 5a. _copytree_preserve_hardlinks keeps single inode across copy
        src = self.base / 'src_fam'
        dst = self.base / 'dst_fam'
        src.mkdir()
        (src / 'primary.tsv').write_text('n_1@@2\td\tf\tH\n')
        os.link(src / 'primary.tsv', src / 'Database_sequences_id.txt')
        flow._copytree_preserve_hardlinks(src, dst)
        self.assertEqual((dst / 'primary.tsv').stat().st_ino, (dst / 'Database_sequences_id.txt').stat().st_ino)

        # 5b. scan_case batches viruses.hmm ONCE across multiple no-HOG + no-Pfam orphan families
        state = self.base / 'work/.hgtstart6'
        fdir = state / 'prepared/filesdir'
        fdir.mkdir(parents=True)
        for nid in ('q0@@1', 'q1@@1', 'q2@@1'):
            (fdir / nid).write_text(f'>{nid}\nMKKLLVLGAVLL\n')
        db = self.base / 'db_vog'
        (db / 'routinedatabase/pfam').mkdir(parents=True)
        (db / 'routinedatabase/vog').mkdir(parents=True)
        (db / 'routinedatabase/pfam/Pfam.hmm').write_text('HMM\n')
        (db / 'routinedatabase/vog/viruses.hmm').write_text('HMM\n')
        groups = [('__nohog__:q0@@1', ['q0@@1']), ('__nohog__:q1@@1', ['q1@@1']), ('HOG:1', ['q2@@1'])]
        plans = {0: [('q0@@1', ['q0@@1'])], 1: [('q1@@1', ['q1@@1'])], 2: [('q2@@1', ['q2@@1'])]}
        hmmscan_calls = []

        tbl_v = 'VOG0001 - q0@@1 - 1e-12 50.0 0.0 1e-12 49.0 0.0\nVOG0002 - q1@@1 - 1e-11 48.0 0.0 1e-11 47.0 0.0\n'

        def _fake_run(cmd, **kw):
            hmmscan_calls.append(cmd)
            tbl = Path(cmd[cmd.index('--tblout') + 1])
            hmm = cmd[-2]
            if hmm.endswith('Pfam.hmm'):
                tbl.write_text('')  # 0 Pfam hits -> q0 and q1 are no-HOG + no-Pfam orphans; q2 has HOG:1
            else:
                tbl.write_text(tbl_v)

        scan_folder = self.base / 'scan_folder'
        args = Namespace(db=str(db), pfam_db=None, th=2, pj=1)
        with patch.object(flow.cs, 'find_tool', return_value='hmmscan'), \
             patch.object(flow.cs, 'run', side_effect=_fake_run), \
             contextlib.redirect_stdout(io.StringIO()):
            flow.scan_case(args, state, [0, 1, 2], groups, scan_folder, plans=plans)
        self.assertEqual(len(hmmscan_calls), 2)  # 1 Pfam + 1 batched VOG across both orphans!
        self.assertIn('VOG0001', (scan_folder / '0.vog').read_text())
        self.assertIn('VOG0002', (scan_folder / '1.vog').read_text())
        self.assertFalse((scan_folder / '2.vog').exists())

        # 5c. #428 Mid-family hot-resume skips units/0..1 with existing outputs.json and runs ONLY unit 2
        fam_p = state / 'families/10'
        for done_u in (0, 1):
            ud = fam_p / 'units' / str(done_u)
            ud.mkdir(parents=True)
            (ud / 'outputs.json').write_text('{"outputs":[],"subgroups":1}')
        called_units = []

        def _fake_family(u_args, st, gid, grp, rws, tbl, scr, stg, rec, pln, u_dest, d_qs, **kw):
            called_units.append(u_dest.name)
            u_dest.mkdir(parents=True, exist_ok=True)
            (u_dest / 'outputs.json').write_text('{"outputs":[],"subgroups":1}')

        record = {
            'orthology_groups': [['u0@@1'], ['u1@@1'], ['u2@@1']],
            'domain_queries': {'u0@@1': ['u0@@1'], 'u1@@1': ['u1@@1'], 'u2@@1': ['u2@@1']},
        }
        u_plan = [('u0@@1', ['u0@@1']), ('u1@@1', ['u1@@1']), ('u2@@1', ['u2@@1'])]
        scan_tbl = self.base / 'scan10.tbl'
        scan_tbl.write_text('')
        scratch = self.base / 'scratch10'
        scratch.mkdir()
        t_args = Namespace(db=str(db), sst='mmseqs', th=1, pj=1, prefilter='off', prefilter_only=False)
        with patch.object(flow, 'family', side_effect=_fake_family):
            flow.typed_family(t_args, state, 10, ('HOG:10', ['u0@@1', 'u1@@1', 'u2@@1']),
                              {'u0@@1': ['u0@@1'], 'u1@@1': ['u1@@1'], 'u2@@1': ['u2@@1']},
                              scan_tbl, scratch, self.base / 'stg10', record, u_plan)
        self.assertEqual(called_units, ['2'])
        self.assertTrue((fam_p / 'outputs.json').is_file())

    def test_6_issue_425_native_incremental_prefilter_retune_delta_trees_zero_rebuild(self):
        """End-to-end #425 verification:
        1) Run with -prefilter on -phu 30 -pdelta 0 -> Case 1 builds fam 0 (hU=45), skips fam 1 (hU=12) & fam 2 (hU=-25);
           Case 2 builds fam 3 (hU=50). (N1 = 2 built trees).
        2) Re-run same workdir with -phu 0 -pdelta 0 --resume -> check_config passes with ZERO error;
           Case 2 stays DONE (0 work); fam 0 & fam 3 `.treefile` st_mtime_ns are 100% UNCHANGED (0 rebuilds);
           fam 2 (hU=-25) is re-scored in memory and stays rejected (0 rebuild); ONLY fam 1 (hU=12) is rebuilt!
        3) Re-run with -phu 30 -pdelta 0 --resume (tightening!) -> 0 trees rebuilt, 0 cases reopened, fam 1 switched to rejected!
        4) Re-run with -prefilter off --resume -> fam 1 restored from backup (0 rebuild!), ONLY fam 2 built!
        """
        workdir = self.base / 'retune_work'
        state = workdir / '.hgtstart6'
        prep = state / 'prepared'
        (prep / 'filesdir').mkdir(parents=True)
        sp_faa = self.base / 'sp.faa'
        sp_faa.write_text(''.join(f'>g{i} gene {i}\nMKKLLVLGAVLL\n' for i in range(4)))
        qid_rows = []
        for i in range(4):
            nid = f'n__{i}@@3702'
            (prep / 'filesdir' / nid).write_text(f'>{nid}\nMKKLLVLGAVLL\n')
            qid_rows.append([nid, f'Eukaryota--Streptophyta--Arabidopsis.g{i}@@3702', f'g{i}', str(sp_faa), '3702',
                             'MULTISEQS', f'HOG:{i}', nid, str(i), 'TARGET'])
        cs.write_qid(str(prep / 'Query_sequences_id.txt'), qid_rows)

        families = [(f'HOG:{i}', [f'n__{i}@@3702']) for i in range(4)]
        cases = [[0, 1, 2], [3]]  # Case 1 owns gids [0, 1, 2]; Case 2 owns gid [3]
        scores_by_gid = {
            0: (45.0, 20.0),   # Passes hu>=30, delta>0
            1: (12.0, 8.0),    # Fails hu>=30, PASSES hu>=0, delta>0 (Delta family!)
            2: (-25.0, -15.0), # Fails both hu>=30 and hu>=0; only builds under -prefilter off!
            3: (50.0, 25.0),   # Passes hu>=30, delta>0 (in Case 2!)
        }

        def _make_args(prefilter='on', pfhu=30.0, pdelta=0.0, step='all'):
            return Namespace(
                fl='sp.faa', db=str(self.base / 'db'), id='3702', prefilter=prefilter,
                pfhu=pfhu, pfai=10.0, pfchs=80.0, pfrank='superkingdom', pfminrank=None,
                pft='0', pfskip=-1, pdelta=pdelta, pdelta_n=3, sst='diamond', clust='hog',
                th=1, pj=1, case=2, case_id=0, step=step, resume=True, force=False, quiet=True,
                max_active_cases=2, node_scratch=False, prefilter_only=False, trees_from_off=None,
                workdir=str(workdir), mode_tag='multiseqs', savestoragespace=False, finalize=False,
                root_method='mad', root_window=0.05, root_outgroup=None,
            )

        manifest = workdir / 'case_commands/manifest.json'
        init_args = _make_args(prefilter='on', pfhu=30.0, pdelta=0.0)
        manifest_data = {
            'schema': 6,
            'representative_scans': True,
            'representative_round1': True,
            'config': flow.config(init_args, 'multiseqs'),
            'families': families,
            'cases': cases,
            'requested': 2,
            'case_n': 2,
            'max_active_cases': 2,
            'node_scratch': False,
        }
        flow.write_commands(init_args, manifest_data, manifest, 'multiseqs')
        flow.atomic(flow.receipt(workdir, 0), 'DONE\n')

        built_calls = []

        def _mock_family(f_args, st, gid, grp, rws, scan_p, scr, stg, ortho=None, plan=None, dest=None, scan_members=None, **kw):
            dest = dest or (st / 'families' / str(gid))
            if (dest / 'outputs.json').is_file():
                return
            built_calls.append(gid)
            rep = grp[1][0]
            hu_val, delta_val = scores_by_gid[gid]
            pf_on = str(getattr(f_args, 'prefilter', 'off')).lower() == 'on'
            rec = {
                'policy': early_prefilter.POLICY,
                'query': rep,
                'all_bucket_hits': True,
                'subjects': 25,
                'decision': 'unresolved',
                'reason': '',
                'levels': [{
                    'skip': '3702', 'ingroup': '33090', 'hU': hu_val,
                    'CHS': 'NA', 'winner': 'NA', 'AI_low': 'NA', 'AI_high': 'NA', 'passed': False,
                    'balanced': {
                        'M_1': 1, 'M_3': 3, 'M_5': 5, 'M_10': 10,
                        'DELTA_1': delta_val, 'DELTA_3': delta_val, 'DELTA_5': delta_val, 'DELTA_10': delta_val,
                        'IN_SPECIES': 10, 'OUT_SPECIES': 20, 'SPECIES_EVIDENCE': 'two_sided', 'UNMAPPED_TAXIDS': 0,
                    },
                    'result': [rep, 'kingdom', 'Viridiplantae', '10', '20', f'{hu_val:.2f}', '50.0', '100.0'],
                    'annotation': [rep, 'kingdom', 'Viridiplantae', f'{hu_val:.2f}'],
                }],
            }
            early_prefilter.apply_delta(rec, f_args.pdelta_n, f_args.pfhu, f_args.pdelta)
            (dest / 'filesdir/member_projections').mkdir(parents=True, exist_ok=True)
            (dest / 'groups').mkdir(parents=True, exist_ok=True)
            (dest / 'groups/groups.tsv').write_text(f'0\t{rep}\t{rep}\t0\n')
            cs.write_qid(str(dest / 'Query_sequences_id.txt'), [rws[rep]])
            (dest / 'primary.tsv').write_text(f'n_db_{gid}@@2\tBacteria--Test--S{gid}\tf\tHOG:{gid}\n')
            os.link(dest / 'primary.tsv', dest / 'Database_sequences_id.txt')
            pf_p = dest / 'filesdir' / (rep + '.prefilter.json')
            if pf_on:
                early_prefilter.write(pf_p, rec)
            if pf_on and rec['decision'] == 'reject':
                proj = {
                    'schema': 1, 'gid': 0, 'representative': rep,
                    'tree_available': False, 'search_only': False, 'search_evidence_mode': 'round1_rejected',
                    'members': [rep],
                    'outputs': [{'member': rep, 'source_query': rep, 'source': pf_p.name,
                                 'path': f'filesdir/{pf_p.name}', 'sha256': flow.digest(pf_p)}],
                }
                (dest / 'filesdir/member_projections/g0.json').write_text(json.dumps(proj))
                (dest / 'outputs.json').write_text(json.dumps({'outputs': [f'filesdir/{pf_p.name}'], 'subgroups': 1}))
            else:
                (dest / 'treedir').mkdir(exist_ok=True)
                tf = dest / 'treedir' / f'g{gid}.treefile'
                tf.write_text(f'(Eukaryota--Streptophyta--Arabidopsis.g{gid}@@3702:0.1,Bacteria--Test--S{gid}@@2:0.2);\n')
                mg = dest / 'filesdir' / f'{rep}_2refseq_merged'
                mg.write_text('>n_db\n Score = 90 bits (1),  Expect = 1e-20,\n')
                outs = [
                    {'member': rep, 'source_query': rep, 'source': mg.name, 'path': f'filesdir/{mg.name}', 'sha256': flow.digest(mg)},
                    {'member': rep, 'source_query': rep, 'source': tf.name, 'path': f'treedir/{tf.name}', 'sha256': flow.digest(tf)},
                ]
                proj = {
                    'schema': 1, 'gid': 0, 'representative': rep,
                    'tree_available': True, 'search_only': False, 'search_evidence_mode': 'round2_merged',
                    'members': [rep], 'outputs': outs,
                }
                (dest / 'filesdir/member_projections/g0.json').write_text(json.dumps(proj))
                out_list = [o['path'] for o in outs] + ([f'filesdir/{pf_p.name}'] if pf_on else [])
                (dest / 'outputs.json').write_text(json.dumps({'outputs': out_list, 'subgroups': 1}))

        with patch.object(flow, 'scan_case'), \
             patch.object(flow, 'ex_case', return_value=None), \
             patch.object(flow, 'vog_case', return_value=None), \
             patch.object(flow, 'family', side_effect=_mock_family), \
             patch.object(flow.cs, 'write_step_complete_summary'), \
             contextlib.redirect_stdout(io.StringIO()):
            # Phase 1: -phu 30 -pdelta 0 (Step 1)
            a1 = _make_args(prefilter='on', pfhu=30.0, pdelta=0.0, step='1')
            flow.run.__wrapped__(a1, 'multiseqs', lambda _: None)
            self.assertEqual(built_calls, [0, 1, 2, 3])
            t0_mtime = (state / 'families/0/treedir/g0.treefile').stat().st_mtime_ns
            t3_mtime = (state / 'families/3/treedir/g3.treefile').stat().st_mtime_ns
            self.assertFalse((state / 'families/1/treedir/g1.treefile').exists())
            self.assertFalse((state / 'families/2/treedir/g2.treefile').exists())

            # Phase 2: Relax to -phu 0 -pdelta 0 --resume on SAME workdir!
            built_calls.clear()
            a2 = _make_args(prefilter='on', pfhu=0.0, pdelta=0.0, step='1')
            flow.run.__wrapped__(a2, 'multiseqs', lambda _: None)
            # ONLY delta family 1 must run! (fam 0 & 3 preserved; fam 2 re-scored in memory & kept rejected; Case 2 stayed DONE!)
            self.assertEqual(built_calls, [1])
            self.assertEqual((state / 'families/0/treedir/g0.treefile').stat().st_mtime_ns, t0_mtime)
            self.assertEqual((state / 'families/3/treedir/g3.treefile').stat().st_mtime_ns, t3_mtime)
            self.assertTrue((state / 'families/1/treedir/g1.treefile').is_file())
            self.assertFalse((state / 'families/2/treedir/g2.treefile').exists())
            t1_mtime = (state / 'families/1/treedir/g1.treefile').stat().st_mtime_ns
            saved_m = flow.load(manifest)
            self.assertEqual(saved_m['config']['parameters']['pfhu'], 0.0)
            self.assertEqual(len(saved_m['prefilter_retune_history']), 1)

            # Phase 3: Tighten back to -phu 30 -pdelta 0 --resume -> ZERO rebuilds, Case 1 & 2 stay DONE!
            built_calls.clear()
            a3 = _make_args(prefilter='on', pfhu=30.0, pdelta=0.0, step='1')
            flow.run.__wrapped__(a3, 'multiseqs', lambda _: None)
            self.assertEqual(built_calls, [])
            self.assertNotIn('treedir/g1.treefile', flow.load(state / 'families/1/outputs.json')['outputs'])

            # Phase 4: Turn prefilter completely OFF (-prefilter off --resume) -> fam 1 restored from backup (0 rebuild!), ONLY fam 2 built!
            built_calls.clear()
            a4 = _make_args(prefilter='off', pfhu=30.0, pdelta=0.0, step='1')
            flow.run.__wrapped__(a4, 'multiseqs', lambda _: None)
            self.assertEqual(built_calls, [2])
            self.assertEqual((state / 'families/1/treedir/g1.treefile').stat().st_mtime_ns, t1_mtime)
            self.assertIn('treedir/g1.treefile', flow.load(state / 'families/1/outputs.json')['outputs'])
            self.assertTrue((state / 'families/2/treedir/g2.treefile').is_file())


if __name__ == '__main__':
    unittest.main(verbosity=2)
