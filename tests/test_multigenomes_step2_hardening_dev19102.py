"""Regression tests for dev19.10.2 multigenomes Step 2 production hardening."""
from __future__ import annotations

import importlib.machinery
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / 'lib') not in sys.path:
    sys.path.insert(0, str(ROOT / 'lib'))


def _load_block(rel_path: str, mod_name: str):
    p = ROOT / rel_path
    loader = importlib.machinery.SourceFileLoader(mod_name, str(p))
    spec = importlib.util.spec_from_loader(mod_name, loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


class MultigenomesStep2HardeningDev19102Tests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def test_1_pre_excluded_candidate_skips_flank_winners_without_keyerror(self):
        infer = _load_block('blocks/inferHGT', 'inferhgt_dev19102_t1')
        db = self.base / 'db'
        (db / 'routinedatabase/taxdump').mkdir(parents=True, exist_ok=True)
        (db / 'routinedatabase/taxdump/nodes.dmp').write_text(
            '1\t|\t1\t|\tno rank\t|\n'
            '2\t|\t1\t|\tsuperkingdom\t|\n'
            '2157\t|\t1\t|\tsuperkingdom\t|\n'
            '28890\t|\t2157\t|\tphylum\t|\n'
            '2234\t|\t28890\t|\tspecies\t|\n'
            '2235\t|\t28890\t|\tspecies\t|\n'
        )
        (db / 'routinedatabase/taxdump/names.dmp').write_text(
            '1\t|\troot\t|\t\t|\tscientific name\t|\n'
            '2\t|\tBacteria\t|\t\t|\tscientific name\t|\n'
            '2157\t|\tArchaea\t|\t\t|\tscientific name\t|\n'
            '28890\t|\tEuryarchaeota\t|\t\t|\tscientific name\t|\n'
            '2234\t|\tArchaeoglobus fulgidus\t|\t\t|\tscientific name\t|\n'
            '2235\t|\tArchaeoglobus profundi\t|\t\t|\tscientific name\t|\n'
        )
        (db / 'routinedatabase/taxdump/merged.dmp').write_text('')

        work = self.base / 'work'
        (work / 'filesdir').mkdir(parents=True, exist_ok=True)
        # Put WP_EDGE at position 1 on contig1 (0 upstream genes -> insufficient_upstream_genes!)
        # and WP_UNSEARCHED_FLANK at position 2 WITH NO BLAST FILE in filesdir (would raise KeyError if _flank_winners called!)
        faa = self.base / 'sp.faa'
        faa.write_text(
            '>WP_EDGE\n' + 'MKTW' * 25 + '\n'
            '>WP_UNSEARCHED_FLANK\n' + 'MKTW' * 25 + '\n'
            '>WP_TAIL\n' + 'MKTW' * 25 + '\n'
            '>WP_UP1\n' + 'MKTW' * 25 + '\n'
            '>WP_OK\n' + 'MKTW' * 25 + '\n'
            '>WP_DN1\n' + 'MKTW' * 25 + '\n'
        )
        gff = self.base / 'sp.gff3'
        gff.write_text(
            '##gff-version 3\n'
            'contig_short\tsrc\tgene\t10\t310\t.\t+\t.\tID=g1\n'
            'contig_short\tsrc\tmRNA\t10\t310\t.\t+\t.\tID=m1;Parent=g1\n'
            'contig_short\tsrc\tCDS\t10\t310\t.\t+\t0\tID=c1;Parent=m1;protein_id=WP_EDGE\n'
            'contig_short\tsrc\tgene\t400\t700\t.\t+\t.\tID=g2\n'
            'contig_short\tsrc\tmRNA\t400\t700\t.\t+\t.\tID=m2;Parent=g2\n'
            'contig_short\tsrc\tCDS\t400\t700\t.\t+\t0\tID=c2;Parent=m2;protein_id=WP_UNSEARCHED_FLANK\n'
            'contig_short\tsrc\tgene\t800\t1100\t.\t+\t.\tID=g3\n'
            'contig_short\tsrc\tmRNA\t800\t1100\t.\t+\t.\tID=m3;Parent=g3\n'
            'contig_short\tsrc\tCDS\t800\t1100\t.\t+\t0\tID=c3;Parent=m3;protein_id=WP_TAIL\n'
            'contig_ok\tsrc\tgene\t10\t310\t.\t+\t.\tID=g4\n'
            'contig_ok\tsrc\tmRNA\t10\t310\t.\t+\t.\tID=m4;Parent=g4\n'
            'contig_ok\tsrc\tCDS\t10\t310\t.\t+\t0\tID=c4;Parent=m4;protein_id=WP_UP1\n'
            'contig_ok\tsrc\tgene\t400\t700\t.\t+\t.\tID=g5\n'
            'contig_ok\tsrc\tmRNA\t400\t700\t.\t+\t.\tID=m5;Parent=g5\n'
            'contig_ok\tsrc\tCDS\t400\t700\t.\t+\t0\tID=c5;Parent=m5;protein_id=WP_OK\n'
            'contig_ok\tsrc\tgene\t800\t1100\t.\t+\t.\tID=g6\n'
            'contig_ok\tsrc\tmRNA\t800\t1100\t.\t+\t.\tID=m6;Parent=g6\n'
            'contig_ok\tsrc\tCDS\t800\t1100\t.\t+\t0\tID=c6;Parent=m6;protein_id=WP_DN1\n'
        )
        (work / 'Query_sequences_id.txt').write_text(
            f'n__0@@2234\tArchaea--Euryarchaeota--Aful.WP_EDGE@@2234\tWP_EDGE\t{faa}\tWP_EDGE\tMULTI\tNA\tNA\tNA\tTARGET\n'
            f'n__1@@2234\tArchaea--Euryarchaeota--Aful.WP_UP1@@2234\tWP_UP1\t{faa}\tWP_UP1\tMULTI\tNA\tNA\tNA\tFLANKING\n'
            f'n__2@@2234\tArchaea--Euryarchaeota--Aful.WP_OK@@2234\tWP_OK\t{faa}\tWP_OK\tMULTI\tNA\tNA\tNA\tTARGET\n'
            f'n__3@@2234\tArchaea--Euryarchaeota--Aful.WP_DN1@@2234\tWP_DN1\t{faa}\tWP_DN1\tMULTI\tNA\tNA\tNA\tFLANKING\n'
        )
        (work / 'Database_sequences_id.txt').write_text(
            ''.join(f'n_90{k}@@2235\tArchaea--Euryarchaeota--Apro.H{k}@@2235\t2235\n' for k in range(1, 6))
        )
        # Provide 5-subject merged flank hits ONLY for WP_UP1, WP_OK, and WP_DN1, deliberately NOT for WP_UNSEARCHED_FLANK!
        hits_5 = ''.join(
            f'>n_90{k}@@2235\nLength=100\n Score = {190 - k} bits (450), Expect = 1e-60\n'
            ' Identities = 95/100 (95%)\n\nQuery  1  MKTW  4\nSbjct  1  MKTW  4\n\n'
            for k in range(1, 6)
        )
        for idx in (0, 1, 2, 3):
            (work / f'filesdir/n__{idx}@@2234_2refseq_merged').write_text(f'Query= n__{idx}@@2234\n\n' + hits_5)

        (work / 'HGT_work.info.txt').write_text(
            '#GeneName\tRole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMSMH_OUT\tMSMH_IN\t'
            'AI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n'
            'Archaea--Euryarchaeota--Aful.WP_EDGE@@2234\tasReceptor\tBacteria\t3936\tArchaea\t3500\t'
            'Bac@@2\tArc@@2234\t45.0(95.0)\t85.0(92.0)\t0.5(90.0)\t1\n'
            'Archaea--Euryarchaeota--Aful.WP_OK@@2234\tasReceptor\tBacteria\t3936\tArchaea\t3500\t'
            'Bac@@2\tArc@@2234\t45.0(95.0)\t85.0(92.0)\t0.5(90.0)\t1\n'
        )

        res = infer.run_hgt_filter(
            workpath=str(work), hgtpath=str(work), dbpath=str(db),
            fl_file=str(faa), gff_file=str(gff),
            taxid='2234', flank_n=1, taxonresolution=3, threads=1,
            minAI=20.0, minHU=40.0, minHBL=0.1, minCH=80.0,
        )
        self.assertEqual(res['hgt_ids'], ['WP_OK'])
        ctx_rows = {ln.split('\t')[0]: ln.split('\t')[-2:] for ln in (work / 'HGT_context_filter.tsv').read_text().splitlines()[1:] if ln.strip()}
        self.assertEqual(ctx_rows['WP_EDGE'], ['excluded', 'insufficient_upstream_genes'])
        self.assertEqual(ctx_rows['WP_OK'], ['retained', 'PASS'])

    def test_2_inferhgt_top_level_lib_sys_path_for_flanking_cases(self):
        env = dict(os.environ)
        env.pop('PYTHONPATH', None)
        code = (
            'import importlib.machinery, importlib.util; '
            f'p = {str(ROOT / "blocks/inferHGT")!r}; '
            'loader = importlib.machinery.SourceFileLoader("infer_sub", p); '
            'spec = importlib.util.spec_from_loader("infer_sub", loader); '
            'm = importlib.util.module_from_spec(spec); loader.exec_module(m); '
            'from lib import flanking_cases; '
            'assert hasattr(flanking_cases, "prepare_shared_flank_batch"); '
            'print("IMPORT_OK")'
        )
        p = subprocess.run([sys.executable, '-c', code], cwd=str(self.base), env=env, capture_output=True, text=True, timeout=30)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn('IMPORT_OK', p.stdout)

    def test_3_nestedin13c_glibc_mismatch_auto_compiles_into_native_cache(self):
        if not shutil.which('cc'):
            self.skipTest('Local C compiler `cc` unavailable')
        import vendor_tools as vt

        fake_root = self.base / 'fake_release'
        platform = 'mac' if sys.platform == 'darwin' else 'linux'
        shutil.copytree(ROOT / 'blocks/nestedin13c_src', fake_root / 'blocks/nestedin13c_src')
        broken_bin = fake_root / 'blocks/native' / platform / 'nestedin13c'
        broken_bin.parent.mkdir(parents=True, exist_ok=True)
        broken_bin.write_text('#!/bin/sh\necho "nestedin13c: /lib64/libc.so.6: version GLIBC_2.34 not found" >&2\nexit 1\n')
        broken_bin.chmod(0o755)

        cache_dir = self.base / 'native_cache'
        vt._NESTED_CACHE.pop(str(broken_bin.resolve()), None)
        old_env = os.environ.get('HGTSTART_NATIVE_CACHE')
        os.environ['HGTSTART_NATIVE_CACHE'] = str(cache_dir)
        try:
            resolved = vt.find_tool('nestedin13c', root=fake_root)
            self.assertTrue(Path(resolved).resolve().is_relative_to(cache_dir.resolve()), resolved)
            ver = subprocess.check_output([resolved, '-version'], text=True).strip()
            self.assertIn('nestedin13c 3.0.0', ver)
            # Second call hits memoized / disk cache immediately
            self.assertEqual(vt.find_tool(str(broken_bin), root=fake_root), resolved)
        finally:
            if old_env is None:
                os.environ.pop('HGTSTART_NATIVE_CACHE', None)
            else:
                os.environ['HGTSTART_NATIVE_CACHE'] = old_env

    def test_4_legacy_manifest_with_saved_force_flag_passes_check_config(self):
        import lib.family_flow as ff

        saved_data = {
            'case_n': 4,
            'requested': 4,
            'max_active_cases': 4,
            'node_scratch': False,
            'config': {
                'mode': 'multigenomes',
                'parameters': {
                    'db': '/db',
                    'fl': 'a.faa,b.faa',
                    'force': False,
                    'resume': False,
                },
            },
        }
        args_ok = SimpleNamespace(
            db='/db', fl='a.faa,b.faa', th=32, pj=2, force=True, resume=True,
            step='2', step2_part='species:1', case=4, case_id=0,
            max_active_cases=None, node_scratch=False,
        )
        ff.check_config(args_ok, 'multigenomes', saved_data)
        self.assertEqual(ff.normalize_legacy_config(ff.config(args_ok, 'multigenomes'), saved_data['config']), saved_data['config'])

        args_bad = SimpleNamespace(
            db='/other_db', fl='a.faa,b.faa', th=32, pj=2, force=False, resume=True,
            step='2', step2_part='species:1', case=4, case_id=0,
            max_active_cases=None, node_scratch=False,
        )
        with self.assertRaisesRegex(ValueError, 'differ from the prepared manifest'):
            ff.check_config(args_bad, 'multigenomes', saved_data)

    def test_5_visualization_pdfs_use_type42_truetype_fonts_zero_type3(self):
        vis = _load_block('blocks/visualization', 'vis_dev19102_t5')
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt

        outdir = self.base / 'reportdir'
        outdir.mkdir(parents=True, exist_ok=True)
        fig, ax = plt.subplots(figsize=(3, 2))
        ax.plot([1, 2, 3], [0.2, 0.5, 0.3])
        ax.set_title('Type42 Font Embedding Check')
        vis._save_fig(fig, str(outdir), 'font_check')
        pdf_bytes = (outdir / 'font_check.pdf').read_bytes()
        self.assertNotIn(b'/Type3', pdf_bytes)


if __name__ == '__main__':
    unittest.main()
