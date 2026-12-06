import importlib.machinery
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / 'lib') not in sys.path:
    sys.path.insert(0, str(ROOT / 'lib'))

import blast_safe
import search_cases as sc
import vendor_tools as vt


def _load_block(name: str):
    path = ROOT / 'blocks' / name
    loader = importlib.machinery.SourceFileLoader(f'mod_{name}_space_test', str(path))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


def _vendor_root() -> Path:
    if (ROOT / 'vendor').exists():
        return ROOT
    alt = ROOT.parent.parent
    if (alt / 'vendor').exists():
        return alt
    return ROOT


class MakeblastdbSpaceFixTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.vroot = _vendor_root()
        cls.bh = _load_block('buildhog')
        cls.bt = _load_block('buildtree')
        if cls.vroot != ROOT:
            cls._orig_bh_find = cls.bh.find_tool
            cls._orig_bt_find = cls.bt.find_tool
            cls.bh.find_tool = lambda name: vt.find_tool(name, root=cls.vroot)
            cls.bt.find_tool = lambda name: vt.find_tool(name, root=cls.vroot)

    @classmethod
    def tearDownClass(cls):
        if getattr(cls, 'vroot', ROOT) != ROOT:
            cls.bh.find_tool = cls._orig_bh_find
            cls.bt.find_tool = cls._orig_bt_find

    def test_1_non_whitespace_paths_are_strict_identity_noop(self):
        with tempfile.TemporaryDirectory(prefix='hgt_nospace_') as tmp:
            faa = os.path.join(tmp, 'sub_Bacteria--Pseudomonadota.faa')
            with open(faa, 'w') as fh:
                fh.write('>n_1@@1224\nMKTLLLTLVVVTIVCLDLGYT\n')
            cmd = blast_safe.prepare_makeblastdb('/vendor/makeblastdb', faa, faa, 'prot')
            self.assertEqual(cmd, ['/vendor/makeblastdb', '-in', faa, '-dbtype', 'prot', '-out', faa])
            self.assertEqual(blast_safe.blast_db_prefix(faa), faa)
            self.assertEqual(os.listdir(tmp), ['sub_Bacteria--Pseudomonadota.faa'])

    def test_2_candidatus_space_filename_buildhog_to_buildtree_roundtrip(self):
        seq_a = 'MKTLLLTLVVVTIVCLDLGYTMDSFKLAGVRWTQYDEHNIPKSLFIVM'
        seq_b = 'MGNKWSKSSIVGWPAIRERMRRAEPAADGVGAVSRDLEKHGAITSSNT'
        with tempfile.TemporaryDirectory(prefix='hgt_cand_') as tmp:
            subdb = Path(tmp) / 'subdb'
            subdb.mkdir()
            b1 = 'Bacteria--Candidatus Kryptoniota'
            b2 = 'Bacteria--Candidatus Cloacimonadota'
            b3 = 'Bacteria--Pseudomonadota'
            f1 = subdb / f'sub_{b1}.faa'
            f2 = subdb / f'sub_{b2}.faa'
            f3 = subdb / f'sub_{b3}.faa'
            f1.write_text(f'>n_101@@111\n{seq_a}\n')
            f2.write_text(f'>n_202@@222\n{seq_b}\n')
            f3.write_text(f'>n_303@@333\n{seq_a}\n')
            (subdb / 'subdb_list.txt').write_text(f'{b1}\t1\n{b2}\t1\n{b3}\t1\n')

            # Step 1a: buildhog makedb_parallel with -sst blastp
            self.bh.makedb_parallel([str(f1), str(f2), str(f3)], threads=3, sst='blastp')
            self.assertTrue(blast_safe.blast_index_exists(str(f1), 'prot'))
            self.assertTrue(blast_safe.blast_index_exists(str(f2), 'prot'))
            self.assertTrue(blast_safe.blast_index_exists(str(f3), 'prot'))
            # Ensure sub_*.faa glob only sees the 3 real bucket FASTAs
            self.assertEqual(
                sorted(p.name for p in subdb.glob('sub_*.faa')),
                sorted([f1.name, f2.name, f3.name]),
            )

            # Step 1b: buildtree search_multi_subdb reuses buildhog's index (0 makeblastdb calls)
            q = Path(tmp) / 'query.faa'
            q.write_text(f'>Q1\n{seq_a}\n')
            out_dir = Path(tmp) / 'out'
            out_dir.mkdir()
            base = str(out_dir / 'Q1')
            mkdb_calls = []
            orig_prepare = blast_safe.prepare_makeblastdb

            def spy_prepare(*args, **kwargs):
                mkdb_calls.append(args)
                return orig_prepare(*args, **kwargs)

            with patch.object(blast_safe, 'prepare_makeblastdb', side_effect=spy_prepare):
                hits, nid2bucket = self.bt.search_multi_subdb(
                    str(q), str(subdb), base, 'blastp', 2, 1e-5
                )
            self.assertEqual(mkdb_calls, [])
            self.assertEqual(nid2bucket.get('n_101@@111'), b1)
            self.assertEqual(nid2bucket.get('n_303@@333'), b3)
            self.assertNotIn('n_202@@222', nid2bucket)

            # Also verify search_multi_subdb_batch + load_multi_subdb_batch with blastp
            batch_dir = Path(tmp) / 'ex_batch'
            self.bt.search_multi_subdb_batch(
                str(q), str(subdb), str(batch_dir), 'blastp', 2, 1e-5, shared=True
            )
            merged_txt = str(out_dir / 'Q1_ex.txt')
            b_hits, b_map = self.bt.load_multi_subdb_batch(
                str(batch_dir), 'Q1', str(subdb), base + '.ex', 'blastp', merged_txt, require_complete=True
            )
            self.assertEqual(b_map.get('n_101@@111'), b1)
            self.assertEqual(b_map.get('n_303@@333'), b3)
            self.assertEqual(len(b_hits), 2)

    def test_3_collision_freedom_between_space_and_underscore_buckets(self):
        seq1 = 'MKTLLLTLVVVTIVCLDLGYTMDSFKLAGVRWTQYDEHNIPKSLFIVM'
        seq2 = 'MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFD'
        with tempfile.TemporaryDirectory(prefix='hgt_coll_') as tmp:
            subdb = Path(tmp) / 'subdb'
            subdb.mkdir()
            b_space = 'Bacteria--Candidatus Kryptoniota'
            b_under = 'Bacteria--Candidatus_Kryptoniota'
            f_space = subdb / f'sub_{b_space}.faa'
            f_under = subdb / f'sub_{b_under}.faa'
            f_space.write_text(f'>n_space@@10\n{seq1}\n')
            f_under.write_text(f'>n_under@@20\n{seq2}\n')
            (subdb / 'subdb_list.txt').write_text(f'{b_space}\t1\n{b_under}\t1\n')

            self.bh.makedb_parallel([str(f_space), str(f_under)], threads=2, sst='blastp')
            q = Path(tmp) / 'q.faa'
            q.write_text(f'>Q\n{seq1}\n>Q2\n{seq2}\n')
            q1 = Path(tmp) / 'q1.faa'
            q1.write_text(f'>Q1\n{seq1}\n')
            hits1, map1 = self.bt.search_multi_subdb(str(q1), str(subdb), str(Path(tmp) / 'o1'), 'blastp', 2, 1e-5)
            self.assertEqual(map1, {'n_space@@10': b_space})

            q2 = Path(tmp) / 'q2.faa'
            q2.write_text(f'>Q2\n{seq2}\n')
            hits2, map2 = self.bt.search_multi_subdb(str(q2), str(subdb), str(Path(tmp) / 'o2'), 'blastp', 2, 1e-5)
            self.assertEqual(map2, {'n_under@@20': b_under})

    def test_4_workspace_directory_with_spaces_round2_and_single_scandb(self):
        seq = 'MKTLLLTLVVVTIVCLDLGYTMDSFKLAGVRWTQYDEHNIPKSLFIVM'
        with tempfile.TemporaryDirectory(prefix='hgt dir with spaces ') as tmp:
            wdir = Path(tmp) / 'sub folder with spaces'
            wdir.mkdir(parents=True)
            src = wdir / 'round2 source.faa'
            src.write_text(f'>n_99@@999\n{seq}\n')
            dmnd_stub = wdir / 'round2 source.faa.dmnd'
            dmnd_stub.write_text('stub\n')
            q = wdir / 'q_rep@@3702'
            q.write_text(f'>q_rep@@3702\n{seq}\n')
            out = wdir / 'tree out'

            with patch.object(sys, 'argv', [
                'buildtree', '-q', str(q), '-db', str(src), '-o', str(out),
                '-th', '1', '-sst', 'blastp', '--search-only',
                '-round2-db', str(dmnd_stub), '-round2-faa', str(src),
            ]):
                rc = self.bt.main()
            self.assertEqual(rc, 0)
            merged = out / 'q_rep@@3702_2refseq_merged'
            self.assertTrue(merged.is_file())
            self.assertIn('>n_99@@999', merged.read_text())

            # Also verify single-file scan_db fallback with spaces in workspace & filename
            out_single = wdir / 'single out'
            with patch.object(sys, 'argv', [
                'buildtree', '-q', str(q), '-db', str(src), '-o', str(out_single),
                '-th', '1', '-sst', 'blastp', '--search-only',
            ]):
                rc2 = self.bt.main()
            self.assertEqual(rc2, 0)
            hmm_txt = out_single / 'q_rep@@3702_2refseq_hmm'
            self.assertTrue(hmm_txt.is_file())
            self.assertIn('>n_99@@999', hmm_txt.read_text())

    def test_5_intron_nucl_blast_database_with_spaces(self):
        nucl_seq = 'ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAGATGGCCATTGTAATGGGCCGCTGAA'
        with tempfile.TemporaryDirectory(prefix='hgt nucl space ') as tmp:
            wdir = Path(tmp) / 'genome dir'
            wdir.mkdir()
            fna = wdir / 'Candidatus genome.fna'
            fna.write_text(f'>ctg1\n{nucl_seq}\n')
            q_fna = wdir / 'query seq.fna'
            q_fna.write_text(f'>q1\n{nucl_seq}\n')
            out_tsv = wdir / 'hits out.tsv'

            mkdb_bin = vt.find_tool('makeblastdb', root=self.vroot)
            blastn_bin = vt.find_tool('blastn', root=self.vroot)
            with patch.object(sc, 'ROOT', self.vroot):
                prefix, outputs = sc.blast_database(fna, mkdb_bin, wdir)
            self.assertFalse(blast_safe.has_whitespace(str(prefix)))
            self.assertTrue(len(outputs) > 0)
            subprocess.run(
                [blastn_bin, '-query', str(q_fna), '-db', str(prefix), '-out', str(out_tsv), '-outfmt', '6'],
                check=True,
            )
            self.assertIn('ctg1', out_tsv.read_text())


if __name__ == '__main__':
    unittest.main()
