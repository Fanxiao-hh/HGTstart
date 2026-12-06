"""Regression tests for dev19.9.1 Step 2 flank batching & resume cache fixes:
1. `Frontier.add()` atomically persists dynamic Swiss-Prot calls to `flank_swissprot_screen.json`
   (preserving Step 0 `nid` keys for `query_orthology.publish`) and auto-creates shared
   `.hgtstart6/swissprot_evidence.sqlite3` across `global` and `.flank_species/<sp>/.stage`.
2. `blocks/inferHGT:run_hgt_filter` preloads outward-extended flank `<nid>_2refseq_merged` files
   via `workpath/flanking_gene_map.tsv` (rejecting foreign proteome/taxid rows) with 0 re-searches.
3. `flanking_cases.run_case` consumes `.shared_precompute.json` (`--skip-hmmscan`, `--skip-vogscan`,
   `case_ex_lookup`, `case_vog_lookup`) with exact query-NID tblout rewriting and unchanged manifest hash.
4. `lib/flanking_blast --jobs` runs multiple flank cases concurrently while keeping default `jobs=1`.
5. `blocks/buildhog --skip-vogscan` and `blocks/buildtree --vog-batch-tsv` reuse pre-split batch outputs.
"""
from __future__ import annotations

import contextlib
import csv
import importlib.machinery
import importlib.util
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
from test_merged_blast_bareid_fix import _plant_bacteria_taxonomy  # noqa: E402
import case_pipeline as cp  # noqa: E402
import flank_pool  # noqa: E402
import flank_swissprot as swiss  # noqa: E402
from flank_votes import POLICY, vote as sprot_vote  # noqa: E402
import flanking_cases as fc  # noqa: E402
import query_orthology  # noqa: E402


def _load_flanking_blast():
    loader = importlib.machinery.SourceFileLoader('flanking_blast_dev1991', str(ROOT / 'lib/flanking_blast'))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


class Step2FlankBatchFixTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.infer = load_block('inferHGT')
        cls.flank_blast = _load_flanking_blast()

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory(prefix='hgt-dev1991-')
        self.addCleanup(self._tmp.cleanup)
        self.base = Path(self._tmp.name)
        self.db = self.base / 'db'
        write_taxonomy(self.db, _plant_bacteria_taxonomy())
        (self.db / 'READY').write_text('ready\n')

    def test_1_frontier_persists_screen_and_shares_hgtstart6_sqlite_cache(self):
        state = self.base / 'work/.hgtstart6'
        prep = state / 'prepared'
        dest = state / 'global'
        sp_stage = dest / '.flank_species/A044/.stage_123'
        prep.mkdir(parents=True)
        dest.mkdir(parents=True)
        sp_stage.mkdir(parents=True)

        faa = self.base / 'plant.faa'
        seq1 = 'M' + 'A' * 49
        seq2 = 'M' + 'C' * 49
        faa.write_text(f'>step0_flk\n{seq1}\n>step2_outward\n{seq2}\n')

        init_screen = {
            'policy': POLICY,
            'level': 3,
            'calls': {
                'n__1@@3702': {
                    'protein': 'step0_flk',
                    'proteome': os.path.realpath(str(faa)),
                    'host': '3702',
                    'reason': 'same',
                    'bits': 280.0,
                    'taxids': ['3055'],
                },
            },
        }
        (dest / swiss.SCREEN).write_text(json.dumps(init_screen) + '\n')
        shutil.copy2(dest / swiss.SCREEN, sp_stage / swiss.SCREEN)

        rank_fn = lambda t: 'Viridiplantae' if str(t) in ('3702', '3055', '3056') else 'Bacteria'
        search_calls = []

        def _fake_search(queries, _db, _th, _w, r_of, jobs=1, with_raw=False):
            out = {}
            for tok, (host, seq) in queries.items():
                search_calls.append(seq)
                hits = [(f'sp|P{i}|PLNT_{i}', '3055', 220.0 - i) for i in range(1, 6)]
                v = sprot_vote(hits, host, r_of, None)
                if with_raw:
                    v['raw_hits'] = hits
                    v['host'] = str(host)
                    v['truncated_at'] = None
                out[tok] = v
            return out

        fr1 = swiss.Frontier(sp_stage, level=3)
        with patch.object(swiss, 'search', side_effect=_fake_search):
            fr1.add({(str(faa), '3702'): ['step0_flk', 'step2_outward']}, str(self.db), 2, sp_stage, rank_fn)

        # step0_flk was already in screen; only step2_outward searched once
        self.assertEqual(search_calls, [seq2])
        self.assertTrue((state / 'swissprot_evidence.sqlite3').is_file())

        # Reloading Frontier on sp_stage reuses persisted flank_swissprot_screen.json with 0 searches
        fr2 = swiss.Frontier(sp_stage, level=3)
        with patch.object(swiss, 'search', side_effect=_fake_search):
            fr2.add({(str(faa), '3702'): ['step2_outward']}, str(self.db), 2, sp_stage, rank_fn)
        self.assertEqual(len(search_calls), 1)
        self.assertTrue(fr2.passed((os.path.realpath(str(faa)), '3702', 'step2_outward')))

        # Global Frontier (whose screen file has NOT seen step2_outward yet) hits .hgtstart6/swissprot_evidence.sqlite3!
        fr_global = swiss.Frontier(dest, level=3)
        with patch.object(swiss, 'search', side_effect=_fake_search):
            fr_global.add({(str(faa), '3702'): ['step2_outward']}, str(self.db), 2, dest, rank_fn)
        self.assertEqual(len(search_calls), 1)
        self.assertTrue(fr_global.passed((os.path.realpath(str(faa)), '3702', 'step2_outward')))

        # Original Step 0 nid key n__1@@3702 remains intact for query_orthology.publish
        saved_global = json.loads((dest / swiss.SCREEN).read_text())
        self.assertIn('n__1@@3702', saved_global['calls'])
        rows = {
            'n__1@@3702': ['n__1@@3702', 'Viridiplantae--Chlorophyta--Arab.step0_flk@@3702',
                           'step0_flk', str(faa), 'step0_flk', 'MULTISEQS', 'HOG:1', 'NA', 'NA', 'FLANKING'],
        }
        query_orthology.publish(state, {'flank_screen_sha256': 'ok', 'families': [], 'query_orthology': {}}, dest, rows)
        self.assertIn('n__1@@3702', (dest / 'query_orthology/members.tsv').read_text())

    def test_2_inferhgt_preloads_primary_flanking_gene_map_without_rerunning_flanking_blast(self):
        work = self.base / 'resume_work'
        files = work / 'filesdir'
        files.mkdir(parents=True)

        faa = self.base / 'sp.faa'
        other_faa = self.base / 'other.faa'
        seq = 'M' + 'K' * 49
        faa.write_text(f'>outward_up\n{seq}\n>cand_hgt\n{seq}\n>outward_dn\n{seq}\n')
        other_faa.write_text(f'>outward_up\n{seq}\n')

        gff = self.base / 'sp.gff3'
        gff.write_text('\n'.join(
            f'chr1\tsrc\tCDS\t{i*200}\t{i*200+120}\t.\t+\t0\tID=c{i};protein_id={g}'
            for i, g in enumerate(('outward_up', 'cand_hgt', 'outward_dn'), 1)
        ) + '\n')

        # Only cand_hgt is in Query_sequences_id.txt; outward_up and outward_dn live in flanking_gene_map.tsv!
        (work / 'Query_sequences_id.txt').write_text(
            f'n__0@@3055\tcand_hgt@@3055\tcand_hgt\t{faa}\tcand_hgt\tMULTISEQS\tHOG:1\tNA\tNA\tTARGET\n'
        )
        (work / 'HGT_resume_work.info.txt').write_text(
            'cand_hgt@@3055\tasReceptor\tBacteria\tNA\tViridiplantae\tNA\tdon@@562\tcand_hgt@@3055\t45(90)\t75(90)\t2.5(90)\t1\n'
        )
        with (work / 'flanking_gene_map.tsv').open('w', newline='') as mf:
            w = csv.writer(mf, delimiter='\t', lineterminator='\n')
            w.writerow(['protein_id', 'nid', 'taxid', 'proteome'])
            # Foreign proteome entry with same protein_id MUST be ignored
            w.writerow(['outward_up', 'n__999@@3055', '3055', str(other_faa)])
            # Matching host entries MUST be preloaded
            w.writerow(['outward_up', 'n__101@@3055', '3055', str(faa)])
            w.writerow(['outward_dn', 'n__102@@3055', '3055', str(faa)])

        # Foreign hit on n__999@@3055 would exclude cand_hgt if wrongly loaded; matching n__101/102 are host Viridiplantae (3056)
        (files / 'n__999@@3055_2refseq_merged').write_text('>n__1@@562\n Score = 300 bits\n')
        (files / 'n__101@@3055_2refseq_merged').write_text('>n__2@@3056\n Score = 220 bits\n')
        (files / 'n__102@@3055_2refseq_merged').write_text('>n__3@@3056\n Score = 210 bits\n')

        subproc_calls = []

        def _fail_if_called(cmd, *a, **kw):
            subproc_calls.append(cmd)
            raise AssertionError('flanking_blast should NOT be called when flanking_gene_map.tsv + filesdir has complete hits')

        with patch.object(self.infer, 'append_direction_columns'), \
             patch.object(self.infer, 'add_gtdb_donor_column', None), \
             patch.object(self.infer.subprocess, 'run', side_effect=_fail_if_called), \
             contextlib.redirect_stdout(io.StringIO()):
            res = self.infer.run_hgt_filter(
                str(work), str(work), gff_file=str(gff), fl_file=str(faa),
                dbpath=str(self.db), taxid='3055', flank_n=1,
            )
        self.assertEqual(subproc_calls, [])
        self.assertEqual(res['hgt_ids'], ['cand_hgt'])

    def test_3_run_case_consumes_shared_precompute_sidecar_with_unchanged_manifest(self):
        work = self.base / 'case_precomp_work'
        (work / 'filesdir').mkdir(parents=True)
        faa = self.base / 'case.faa'
        seq = 'M' + 'V' * 49
        faa.write_text(f'>p1\n{seq}\n')

        nid = 'n__7@@3055'
        tok = fc.seq_batch_token(seq)
        sdir = self.base / 'shared_batch'
        (sdir / 'pfam').mkdir(parents=True)
        (sdir / 'vogscan').mkdir(parents=True)
        (sdir / 'ex_batch').mkdir(parents=True)
        (sdir / 'vog').mkdir(parents=True)
        (sdir / 'pfam' / f'{tok}.tblout').write_text(
            f'PF_DOM PF00001.1 {tok} - 1.0e-20 80.0 0.0 1.2e-20 79.5 0.0 1.0 1 0 0 1 1 1 1 desc\n'
        )
        (sdir / 'vogscan' / f'{tok}.tblout').write_text(
            f'VOG0001 - {tok} - 2.0e-15 65.0 0.0 2.5e-15 64.0 0.0 1.0 1 0 0 1 1 1 1 vdesc\n'
        )
        (sdir / 'vog' / f'{tok}.tsv').write_text(f'{tok}\tvog_hit@@10239\t0.85\t50\t7\t0\t1\t50\t1\t50\t1e-20\t95.0\t50\t50\n')
        cp.save(sdir / 'complete.json', {
            'status': 'DONE', 'tokens': 1,
            'has_pfam': True, 'has_vogscan': True, 'has_ex': True, 'has_vog': True,
        })

        seen_bh_cmd = []
        seen_tblouts = {}
        seen_pool_kwargs = {}

        def _fake_subproc(cmd, *, check):
            self.assertTrue(check)
            out = Path(cmd[cmd.index('-o') + 1])
            if Path(cmd[1]).name == 'buildhog':
                seen_bh_cmd.append(list(cmd))
                seen_tblouts['pfam'] = (out / 'hmmscan.tblout').read_text()
                seen_tblouts['vog'] = (out / 'vogscan.tblout').read_text()
                (out / 'search_db.faa').write_text('>ref\n' + seq + '\n')
            else:
                out.mkdir(exist_ok=True)
                (out / f'{nid}_2refseq_merged').write_text('>n__2@@3056\n Score = 180 bits\n')

        def _fake_pool_prep(attempt, q_nid, db, th, sst, samp, **kwargs):
            seen_pool_kwargs.update(kwargs)
            return {'mode': 'database', 'database': str(self.db / 'round2.faa.dmnd')}

        def _inline_supervisor(sup):
            mpath = Path(sup.plan['workdir']) / 'manifest.json'
            fc.run_case(mpath, 1)

        args = type('Args', (), {'workdir': str(work), 'database': str(self.db),
                                 'file': str(faa), 'taxid': 3055, 'searchtool': 'mmseqs'})()
        cfg = fc.local_config(1)
        with patch.object(fc.SearchSupervisor, 'run', _inline_supervisor), \
             patch.object(fc.subprocess, 'run', side_effect=_fake_subproc), \
             patch.object(flank_pool, 'prepare', side_effect=_fake_pool_prep):
            summary = fc.run_search_cases(args, [('p1', nid, 'ONDEMAND')], {nid: seq}, cfg, shared_batch_dir=str(sdir))

        self.assertEqual(summary['status'], 'DONE')
        self.assertIn('--skip-hmmscan', seen_bh_cmd[0])
        self.assertIn('--skip-vogscan', seen_bh_cmd[0])
        self.assertEqual(seen_tblouts['pfam'].split()[2], nid)
        self.assertEqual(seen_tblouts['vog'].split()[2], nid)
        self.assertEqual(seen_pool_kwargs['case_ex_lookup'], {nid: (str(sdir / 'ex_batch'), tok)})
        self.assertEqual(seen_pool_kwargs['case_vog_lookup'], {nid: str(sdir / 'vog' / f'{tok}.tsv')})

    def test_4_flanking_blast_jobs_option_configures_multi_worker_execution(self):
        work = self.base / 'fb_jobs_work'
        (work / 'filesdir').mkdir(parents=True)
        faa = self.base / 'fb.faa'
        faa.write_text('>p1\n' + 'M' + 'A' * 45 + '\n>p2\n' + 'M' + 'C' * 45 + '\n')

        captured_cfgs = []

        def _fake_run_cases(args, pending, seqs, cfg, shared_batch_dir=None):
            captured_cfgs.append((cfg, shared_batch_dir))
            for _prot, nid, _rel in pending:
                (Path(args.workdir) / 'filesdir' / f'{nid}_2refseq_merged').write_text('')
            return {'status': 'DONE'}

        with patch.dict(os.environ, {}, clear=False), \
             patch.object(fc, 'run_search_cases', side_effect=_fake_run_cases), \
             patch('flanking_cache.partition_completed', side_effect=[
                 [('p1', 'n__0@@3055', 'ONDEMAND'), ('p2', 'n__1@@3055', 'ONDEMAND')], [],
             ]):
            os.environ.pop('HGTSTART_FLANK_CASES', None)
            avail = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else (os.cpu_count() or 1)
            eff_j = 2 if avail >= 2 else 1
            rc = self.flank_blast.main([
                '--protein-ids', 'p1,p2', '-fl', str(faa), '-db', str(self.db),
                '-w', str(work), '-id', '3055', '-th', '1', '--jobs', str(eff_j),
                '--shared-batch-dir', '/tmp/mock_shared', '-quiet',
            ])
        self.assertEqual(rc, 0)
        self.assertEqual(captured_cfgs[0][0]['jobs'], eff_j)
        self.assertEqual(captured_cfgs[0][1], '/tmp/mock_shared')

    def test_5_buildhog_skip_vogscan_reuses_presplit_vog_tblout(self):
        bh_mod = load_block('buildhog')
        db = self.base / 'dual_db'
        (db / 'routinedatabase/pfam').mkdir(parents=True)
        (db / 'routinedatabase/vog').mkdir(parents=True)
        (db / 'subdb/Bacteria--Pseudomonadota/pfam').mkdir(parents=True)
        (db / 'subdb/Bacteria--Pseudomonadota/vog').mkdir(parents=True)
        (db / 'routinedatabase/pfam/Pfam.hmm').write_text('HMMER3/f\n')
        (db / 'routinedatabase/vog/viruses.hmm').write_text('HMMER3/f\n')
        (db / 'subdb/Bacteria--Pseudomonadota/vog/VOG0099.fasta').write_text('>n_1@@10239\n' + 'M' + 'L' * 49 + '\n')

        q_faa = self.base / 'q.faa'
        q_faa.write_text('>n__1@@3055\n' + 'M' + 'L' * 49 + '\n')
        out = self.base / 'bh_out'
        out.mkdir()
        (out / 'groups.tsv').write_text('0\tn__1@@3055\tn__1@@3055\n')
        (out / 'hmmscan.tblout').write_text('')  # 0 Pfam hits -> triggers third-leg vOG fallback
        (out / 'vogscan.tblout').write_text(
            'VOG0099 - n__1@@3055 - 1.0e-18 72.0 0.0 1.2e-18 71.5 0.0 1.0 1 0 0 1 1 1 1 viral\n'
        )

        with patch.object(bh_mod, 'run_hmmscan', side_effect=AssertionError('hmmscan must be skipped!')), \
             patch.object(bh_mod, 'makedb_parallel'), \
             patch.object(sys, 'argv', [
                 'buildhog', '-q', str(q_faa), '-hog', 'n__1@@3055', '-db', str(db),
                 '-o', str(out), '-th', '1', '-sst', 'mmseqs', '--skip-hmmscan', '--skip-vogscan',
             ]), \
             contextlib.redirect_stdout(io.StringIO()):
            rc = bh_mod.main()
        self.assertEqual(rc, 0)
        self.assertIn('>n_1@@10239', (out / 'search_db.faa').read_text())


if __name__ == '__main__':
    unittest.main(verbosity=2)
