"""Regression tests for dev19.8.3 legacy Step 0 flank_swissprot_screen.json compatibility:
1. End-to-end Step 2 (`--step 2 --case 2`) on a legacy dev19.1 workspace whose
   `prepared/flank_swissprot_screen.json` has `{"policy": "swiss-same-else-thin-v1", "level": 3,
   "calls": {"old": "same", ...}}` and `flank_screen_sha256` in `manifest.json`:
   - `prepared/flank_swissprot_screen.json` remains byte-for-byte untouched;
   - Working copy `dest/flank_swissprot_screen.json` upgrades cleanly to current `POLICY` with
     `calls={}` and preserves `flank_swissprot_screen.legacy_step0.json`;
   - `Frontier.enabled` stays `True` (never raises `ValueError`), legacy `calls` never leak into
     new decisions, and `Frontier.add()` dynamically batch-evaluates candidate flanks via MMseqs2
     Swiss-Prot (`decision_database == 'Swiss-Prot'`).
2. Direct `Frontier(work, level)` initialization upgrades legacy policy (including missing `level`),
   while still raising `ValueError` on genuine `level` mismatch when `policy == POLICY`.
3. `Frontier.add()` reuses project-global `swissprot_evidence.sqlite3` SHA256 entries matching
   `POLICY` + `db_stamp` while ignoring legacy-policy SQLite rows.
4. `query_orthology.publish` cleanly handles upgraded `multiseqs` legacy flank screens (`Fungi 104`).
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'lib'), str(ROOT / 'tests'), str(ROOT)]

from test_hgt_direction import load_block, write_taxonomy  # noqa: E402
from test_merged_blast_bareid_fix import _plant_bacteria_taxonomy  # noqa: E402
import caller_steps as cs  # noqa: E402
import family_flow as flow  # noqa: E402
import flank_swissprot as swiss  # noqa: E402
from flank_votes import POLICY, vote as sprot_vote  # noqa: E402
import query_orthology  # noqa: E402


class LegacyFlankPolicyCompatTests(unittest.TestCase):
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
        write_taxonomy(self.db, _plant_bacteria_taxonomy())
        rdb = self.db / 'routinedatabase'
        (rdb / 'TimeLine.txt').write_text('x\tx\t2\t3000\nx\tx\t33090\t1000\n')
        (rdb / 'taxonomy').symlink_to(rdb / 'taxdump')

    def test_1_dev191_legacy_flank_screen_upgrades_end_to_end_in_step2_with_dynamic_mmseqs_recompute(self):
        wroot = self.base / 'fungi_like_dev191'
        state = wroot / '.hgtstart6'
        prep = state / 'prepared'
        (prep / 'filesdir').mkdir(parents=True)
        (prep / 'groups').mkdir(parents=True)

        faa = self.base / 'host.faa'
        fna = self.base / 'host.fna'
        gff = self.base / 'host.gff3'
        # Distinct 46-aa sequences for g1 (left flank), g2 (HGT candidate), g3 (right flank)
        seq_g1 = 'M' + 'A' * 45
        seq_g2 = 'M' + 'C' * 45
        seq_g3 = 'M' + 'D' * 45
        faa.write_text(f'>g1\n{seq_g1}\n>g2\n{seq_g2}\n>g3\n{seq_g3}\n')
        fna.write_text('>c1\n' + ('ATG' + 'GCT' * 45 + 'TAA') * 4 + '\n')
        gff.write_text('\n'.join(
            f'c1\t.\tgene\t{i*150+1}\t{i*150+140}\t.\t+\t.\tID=gene{i}\n'
            f'c1\t.\tmRNA\t{i*150+1}\t{i*150+140}\t.\t+\t.\tID=mrna{i};Parent=gene{i}\n'
            f'c1\t.\tCDS\t{i*150+1}\t{i*150+140}\t.\t+\t0\tID=cds{i};Parent=mrna{i};protein_id=g{i}'
            for i in (1, 2, 3)
        ) + '\n')
        (prep / 'COREids.txt').write_text('')
        (prep / '.hgtstart_step0.json').write_text('{"flank_locus_policy":"coding-v1"}\n')

        # Write exact dev19.1 legacy Step 0 flank_swissprot_screen.json!
        # Notice g1 is marked 'same' in legacy calls — our fix MUST NOT trust legacy 'g1' or 'old',
        # and MUST dynamically recompute both g1 and g3 via Frontier.add()!
        legacy_screen_obj = {
            'policy': 'swiss-same-else-thin-v1',
            'level': 3,
            'calls': {
                'old': 'same',
                'n__1@@3055': {
                    'protein': 'g1',
                    'proteome': os.path.realpath(str(faa)),
                    'host': '3055',
                    'reason': 'same',
                    'bits': 999,
                    'taxids': ['3056'],
                },
            },
        }
        legacy_raw_bytes = (json.dumps(legacy_screen_obj, sort_keys=True) + '\n').encode()
        (prep / swiss.SCREEN).write_bytes(legacy_raw_bytes)
        legacy_sha256 = hashlib.sha256(legacy_raw_bytes).hexdigest()

        qid_rows = [
            ['n__2@@3055', 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.g2@@3055', 'g2',
             str(faa), 'g2', 'MULTISEQS', 'HOG:0', 'NA', 'NA', 'TARGET'],
        ]
        cs.write_qid(str(prep / 'Query_sequences_id.txt'), qid_rows)
        (prep / 'filesdir/n__2@@3055').write_text(f'>n__2@@3055\n{seq_g2}\n')

        ecoli_on = 'Bacteria--Pseudomonadota--Escherichia_coli.n_88888@@562'
        kleb_on = 'Bacteria--Pseudomonadota--Klebsiella_pneumoniae.k1@@573'
        volvox_sis = 'Viridiplantae--Chlorophyta--Volvox_carteri.v2@@3056'
        arab_in = 'Viridiplantae--Chlorophyta--Arabidopsis_thaliana.at1@@3702'
        out_leaf = 'Out--o2@@401'
        og_file = self.base / 'og.txt'
        og_file.write_text(f'{out_leaf}\n')

        fdir = state / 'families/0'
        (fdir / 'filesdir').mkdir(parents=True)
        (fdir / 'treedir').mkdir(parents=True)
        (fdir / 'groups').mkdir(parents=True)
        cs.write_qid(str(fdir / 'Query_sequences_id.txt'), qid_rows)
        rel_m = 'filesdir/n__2@@3055_2refseq_merged'
        (fdir / rel_m).write_text(
            '>n_88888@@562\n Score = 145 bits (100),  Expect = 1e-65,\n'
            '>n__573@@573\n Score = 135 bits (100),  Expect = 1e-60,\n'
            '>n__3056@@3056\n Score = 95 bits (100),  Expect = 1e-35,\n'
            '>n__3702@@3702\n Score = 45 bits (100),  Expect = 1e-10,\n'
        )
        rel_t = f'treedir/{qid_rows[0][1]}.treefile'
        (fdir / rel_t).write_text(
            f'({out_leaf}:1.0,({arab_in}:0.8,'
            f'({kleb_on}:0.2,({ecoli_on}:0.15,({qid_rows[0][1]}:0.1,{volvox_sis}:0.1)96:0.25)96:0.25)95:0.35)95:0.4);\n'
        )
        (fdir / 'groups/groups.tsv').write_text('0\tn__2@@3055\tn__2@@3055\t0\n')
        (fdir / 'Database_sequences_id.txt').write_text(
            f'n_88888@@562\t{ecoli_on}\n'
            f'n__573@@573\t{kleb_on}\n'
            f'n__3056@@3056\t{volvox_sis}\n'
            f'n__3702@@3702\t{arab_in}\n'
            f'n__401@@401\t{out_leaf}\n'
        )
        (fdir / 'outputs.json').write_text(json.dumps({'outputs': [rel_m, rel_t]}))

        flow.atomic(flow.receipt(wroot, 0), 'DONE\n')
        flow.atomic(flow.receipt(wroot, 1, 1), 'DONE\n')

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

        families = [('HOG:0', ['n__2@@3055'])]
        manifest_data = {
            'schema': 6, 'representative_scans': True, 'representative_round1': True,
            'flank_screen_sha256': legacy_sha256,
            'config': flow.config(_make_args(), 'singlegenome'),
            'families': families, 'cases': [[0]],
            'requested': 1, 'case_n': 1, 'max_active_cases': 1, 'node_scratch': False,
        }
        (wroot / 'case_commands').mkdir(parents=True)
        (wroot / 'case_commands/manifest.json').write_text(json.dumps(manifest_data))
        (wroot / 'case_commands/step1.commands.sh').write_text('#!/bin/sh\ncd /tmp && echo 1\n')

        # 1) Global Step 2 prepare: must NOT raise ValueError and must NOT touch prepared/flank_swissprot_screen.json!
        flow.run(_make_args(step='2', case=2, case_id=0, step2_part='prepare'), 'singlegenome', lambda _: None)
        self.assertEqual(hashlib.sha256((prep / swiss.SCREEN).read_bytes()).hexdigest(), legacy_sha256)

        dest_global = state / 'global'
        upgraded_screen = json.loads((dest_global / swiss.SCREEN).read_text())
        self.assertEqual(upgraded_screen['policy'], POLICY)
        self.assertEqual(upgraded_screen['level'], 3)
        self.assertEqual(upgraded_screen['calls'], {})
        self.assertEqual(upgraded_screen['upgraded_from_policy'], 'swiss-same-else-thin-v1')
        self.assertEqual((dest_global / swiss.LEGACY_SCREEN_BACKUP).read_bytes(), legacy_raw_bytes)

        # 2) Run shards 1..2
        env_patch = dict(os.environ)
        env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')
        with patch.dict(os.environ, env_patch):
            for cid in (1, 2):
                flow.run(_make_args(step='2', case=2, case_id=cid), 'singlegenome', lambda _: None)

        # 3) Run global --annotate-only via inferHGT directly in-process so we spy on Frontier.add -> swiss.search!
        searched_sequences = []

        def _fake_swiss_search(queries, _db, _threads, _work, rank_of, jobs=1, with_raw=False):
            out = {}
            for tok, (host, seq) in queries.items():
                searched_sequences.append(seq)
                hits = [(f'sp|P0000{i}|HOST_{i}', '3056', 250.0 - i) for i in range(1, 6)]
                v = sprot_vote(hits, host, rank_of, None)
                if with_raw:
                    v['raw_hits'] = hits
                    v['host'] = str(host)
                    v['truncated_at'] = None
                out[tok] = v
            return out

        with patch.object(self.infer.flank_swissprot, 'search', side_effect=_fake_swiss_search):
            self.infer._build_hgt_info_from_nestedin13(str(dest_global), str(dest_global), dbpath=str(self.db), cutoff=70.0, threads=2)
            self.infer.run_add_annotation(str(dest_global), str(self.db), minAI=20.0, minHU=40.0, minHBL=0.1, minCH=80.0, threads=2)
            self.infer.run_hgt_filter(
                str(dest_global), str(dest_global),
                gff_file=str(gff), taxonresolution=3, dbpath=str(self.db),
                fl_file=str(faa), threads=2, taxid='3055', singleseq=False, nofilter=False, flank_n=1,
            )

        # BOTH g1 (even though it was in legacy calls!) AND g3 MUST have been dynamically searched in 1 batch!
        self.assertEqual(sorted(searched_sequences), sorted([seq_g1, seq_g3]))

        ev_tsv = dest_global / 'HGT_flank_frontier_evidence.tsv'
        if ev_tsv.is_file():
            with ev_tsv.open() as f:
                ev_rows = list(csv.DictReader(f, delimiter='\t'))
            for er in ev_rows:
                self.assertEqual(er['decision_database'], 'Swiss-Prot')

        final_p = dest_global / 'HGT_final_info.txt'
        with final_p.open() as f:
            f_rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(len(f_rows), 1)
        self.assertEqual(f_rows[0]['Shortname'], 'g2')
        self.assertEqual(f_rows[0]['Role'], 'asReceptor')

    def test_2_direct_frontier_init_upgrades_legacy_policy_and_missing_level_without_disabling(self):
        w1 = self.base / 'direct_frontier_legacy'
        w1.mkdir()
        (w1 / swiss.SCREEN).write_text(json.dumps({
            'policy': 'swiss-same-else-thin-v1',
            'calls': {'old': 'same'},  # level intentionally omitted!
        }))
        fr = swiss.Frontier(w1, level=2)
        self.assertTrue(fr.enabled)
        self.assertEqual(fr.calls, {})
        self.assertEqual(fr.upgraded_from_policy, 'swiss-same-else-thin-v1')
        upgraded = json.loads((w1 / swiss.SCREEN).read_text())
        self.assertEqual(upgraded['policy'], POLICY)
        self.assertEqual(upgraded['level'], 2)
        self.assertEqual(upgraded['calls'], {})
        self.assertTrue((w1 / swiss.LEGACY_SCREEN_BACKUP).is_file())

        # Genuine level mismatch under the SAME current POLICY must STILL raise ValueError!
        w2 = self.base / 'same_policy_rank_mismatch'
        w2.mkdir()
        (w2 / swiss.SCREEN).write_text(json.dumps({
            'policy': POLICY,
            'level': 1,
            'calls': {},
        }))
        with self.assertRaisesRegex(ValueError, 'Flank screening policy or taxonomic rank differs from Step 0'):
            swiss.Frontier(w2, level=3)

    def test_3_frontier_add_reuses_global_sqlite_sha256_cache_under_current_policy_only(self):
        proj = self.base / 'proj_cache_test'
        work = proj / 'species1/.hgtstart6/global'
        work.mkdir(parents=True)
        (work / swiss.SCREEN).write_text(json.dumps({'policy': 'swiss-same-else-thin-v1', 'level': 3, 'calls': {'old': 'same'}}))

        seq_cached = 'M' + 'E' * 45
        seq_legacy_only = 'M' + 'F' * 45
        faa = proj / 'sp.faa'
        faa.write_text(f'>flk_cached\n{seq_cached}\n>flk_legacy\n{seq_legacy_only}\n')

        fake_stamp = {'mock_db': 1}
        stamp_str = json.dumps(fake_stamp, sort_keys=True)
        rank_fn = lambda t: 'Eukaryota' if str(t) in ('3055', '3056') else 'Bacteria'
        raw_hits = [(f'sp|Q{i}|EUK_{i}', '3056', 300.0 - i) for i in range(1, 6)]
        cached_rec = sprot_vote(raw_hits, '3055', rank_fn, None)
        cached_rec.update(raw_hits=raw_hits, host='3055', truncated_at=None)

        conn = sqlite3.connect(str(proj / 'swissprot_evidence.sqlite3'))
        with conn:
            conn.execute('CREATE TABLE hits(source TEXT, sha256 TEXT, protein TEXT, data TEXT, policy TEXT, db_stamp TEXT, host TEXT, PRIMARY KEY(source, sha256))')
            conn.execute('CREATE TABLE hit_engine(source TEXT, sha256 TEXT, engine TEXT, PRIMARY KEY(source, sha256))')
            conn.execute(
                'INSERT INTO hits VALUES(?,?,?,?,?,?,?)',
                ('swiss', hashlib.sha256(seq_cached.encode()).hexdigest(), 'flk_cached',
                 json.dumps(cached_rec, sort_keys=True), POLICY, stamp_str, '3055'),
            )
            # Legacy policy row for seq_legacy_only MUST be ignored!
            conn.execute(
                'INSERT INTO hits VALUES(?,?,?,?,?,?,?)',
                ('swiss', hashlib.sha256(seq_legacy_only.encode()).hexdigest(), 'flk_legacy',
                 json.dumps(cached_rec, sort_keys=True), 'swiss-same-else-thin-v1', stamp_str, '3055'),
            )
            conn.commit()
        conn.close()

        searched_seqs = []

        def _spy_search(queries, _db, _th, _w, r_of, jobs=1, with_raw=False):
            res = {}
            for tok, (host, seq) in queries.items():
                searched_seqs.append(seq)
                v = sprot_vote(raw_hits, host, r_of, None)
                if with_raw:
                    v['raw_hits'] = raw_hits
                    v['host'] = str(host)
                    v['truncated_at'] = None
                res[tok] = v
            return res

        fr = swiss.Frontier(work, level=3)
        self.assertTrue(fr.enabled)
        import flanking_cases as fc
        with patch.object(fc, 'database_stamp', return_value=fake_stamp), \
             patch.object(swiss, 'search', side_effect=_spy_search):
            fr.add({(str(faa), '3055'): ['flk_cached', 'flk_legacy']}, str(self.db), 2, work, rank_fn)

        # Only seq_legacy_only was searched; seq_cached was served from project-global SQLite cache!
        self.assertEqual(searched_seqs, [seq_legacy_only])
        real_faa = os.path.realpath(str(faa))
        self.assertTrue(fr.passed((real_faa, '3055', 'flk_cached')))
        self.assertTrue(fr.passed((real_faa, '3055', 'flk_legacy')))

    def test_4_query_orthology_publish_tolerates_upgraded_legacy_flank_screen_on_multiseqs(self):
        state = self.base / 'qo_multiseqs/.hgtstart6'
        prep = state / 'prepared'
        dest = state / 'global'
        prep.mkdir(parents=True)
        dest.mkdir(parents=True)

        legacy = {
            'policy': 'swiss-same-else-thin-v1',
            'level': 3,
            'calls': {
                'old': 'same',
                'n__9@@3055': 'same',
            },
        }
        (prep / swiss.SCREEN).write_text(json.dumps(legacy))
        shutil.copy2(prep / swiss.SCREEN, dest / swiss.SCREEN)
        swiss.ensure_compatible_screen_file(dest / swiss.SCREEN, default_level=3)

        rows = {
            'n__9@@3055': ['n__9@@3055', 'Sp--Ph--Gn.flk9@@3055', 'flk9', 'sp.faa', 'flk9', 'MULTISEQS', 'HOG:F9', 'NA', 'NA', 'FLANKING'],
        }
        data = {
            'flank_screen_sha256': 'dummy_sha',
            'families': [],
            'query_orthology': {'policy': 'legacy'},
        }
        query_orthology.publish(state, data, dest, rows)
        members_txt = (dest / 'query_orthology/members.tsv').read_text()
        self.assertIn('n__9@@3055', members_txt)
        self.assertIn('excluded_flanking', members_txt)


if __name__ == '__main__':
    unittest.main(verbosity=2)
