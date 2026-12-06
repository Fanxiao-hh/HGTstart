"""Regression tests for dev19.10.3 compare HGT/CORE deduplication and GPFS batch/collation speedups."""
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
from unittest.mock import patch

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


class CompareDedupAndGpfsFastDev19103Tests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def test_1_compare_deduplicates_overlapping_hgt_and_core_ids_without_duplicate_query_error(self):
        comp = _load_block('blocks/compare', 'compare_dev19103_t1')
        import search_cases as sc

        # 1a. Direct pfam_domains call with duplicate IDs writes strictly unique FASTA headers
        hmm = self.base / 'Pfam.hmm'
        for suf in ('', '.h3f', '.h3i', '.h3m', '.h3p'):
            Path(str(hmm) + suf).write_text('mock')
        seen_queries = []

        def _fake_sc_run(query, out, cmd, dbs, threads, kind):
            entries = sc.read_queries(query)  # Would raise ValueError('Duplicate query identity') if not deduped!
            seen_queries.extend(h for h, _ in entries)
            Path(out).write_text('')
            return True

        prots = {'P_OVERLAP': 'MKTW' * 20, 'P_CORE': 'MAAA' * 20}
        with patch.object(comp, '_find_hmmscan', return_value='/vendor/hmmscan'), \
             patch.object(sc, 'run', side_effect=_fake_sc_run):
            res = comp.pfam_domains(prots, ['P_OVERLAP', 'P_CORE', 'P_OVERLAP'], str(hmm), str(self.base), 2)
        self.assertEqual(seen_queries, ['P_CORE', 'P_OVERLAP'])
        self.assertEqual(set(res.keys()), {'P_CORE', 'P_OVERLAP'})

        # 1b. Full blocks/compare CLI run where COREids.txt overlaps HGTids.txt (like 23/44 Archaea 44 species!)
        gnm = self.base / 'genome.fna'
        cds1 = 'ATG' + 'GCT' * 30 + 'TAA'
        cds2 = 'ATG' + 'TTC' * 30 + 'TAG'
        gnm.write_text('>chr1\n' + cds1 + 'A' * 50 + cds2 + '\n')
        faa = self.base / 'prot.faa'
        faa.write_text('>P_OVERLAP\n' + 'M' + 'A' * 30 + '\n>P_CORE\n' + 'M' + 'F' * 30 + '\n')
        gff = self.base / 'annot.gff3'
        l1 = len(cds1)
        s2 = l1 + 51
        e2 = l1 + 50 + len(cds2)
        gff.write_text(
            '##gff-version 3\n'
            f'chr1\tsrc\tgene\t1\t{l1}\t.\t+\t.\tID=g1\n'
            f'chr1\tsrc\tmRNA\t1\t{l1}\t.\t+\t.\tID=m1;Parent=g1\n'
            f'chr1\tsrc\tCDS\t1\t{l1}\t.\t+\t0\tID=c1;Parent=m1;protein_id=P_OVERLAP\n'
            f'chr1\tsrc\tgene\t{s2}\t{e2}\t.\t+\t.\tID=g2\n'
            f'chr1\tsrc\tmRNA\t{s2}\t{e2}\t.\t+\t.\tID=m2;Parent=g2\n'
            f'chr1\tsrc\tCDS\t{s2}\t{e2}\t.\t+\t0\tID=c2;Parent=m2;protein_id=P_CORE\n'
        )
        hgt_f = self.base / 'HGTids.txt'
        core_f = self.base / 'COREids.txt'
        hgt_f.write_text('P_OVERLAP\nP_OVERLAP\n')
        core_f.write_text('P_OVERLAP\nP_CORE\nP_CORE\n')
        outdir = self.base / 'CompareOut'
        outdir.mkdir()

        p = subprocess.run(
            [sys.executable, str(ROOT / 'blocks/compare'),
             '-gnm', str(gnm), '-prot', str(faa), '-gff3', str(gff),
             '-hgt-ids', str(hgt_f), '-core-ids', str(core_f), '-outdir', str(outdir), '-threads', '1'],
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(p.returncode, 0, p.stderr)
        gf_lines = [ln.split('\t') for ln in (outdir / 'gene_features.tsv').read_text().splitlines()[1:] if ln.strip()]
        gf_by_id = [r[0] for r in gf_lines]
        self.assertEqual(gf_by_id, ['P_OVERLAP', 'P_CORE'])
        type_by_id = {r[0]: r[1] for r in gf_lines}
        self.assertEqual(type_by_id['P_OVERLAP'], 'hgt')
        self.assertEqual(type_by_id['P_CORE'], 'core')

    def test_2_search_cases_defaults_to_single_batch_while_preserving_flank_cases(self):
        import flanking_cases as fc
        import search_cases as sc

        # flanking_cases.local_config default remains 494 for per-protein flanking_blast
        self.assertEqual(fc.local_config(1)['cases'], 494)
        # search_cases default_cases=None yields cases == jobs == 1
        self.assertEqual(fc.local_config(1, None, jobs=1, default_cases=None)['cases'], 1)
        self.assertEqual(fc.local_config(2, None, jobs=3, default_cases=None)['cases'], 3)

        # End-to-end search_cases.run without HGTSTART_SEARCH_CASES executes ONE batch case across 25 queries
        root = self.base / 'sc_bundle'
        lib = root / 'lib'
        lib.mkdir(parents=True)
        platform = 'mac' if sys.platform == 'darwin' else 'linux'
        vendor = root / 'vendor' / platform
        vendor.mkdir(parents=True)
        for name in ('case_pipeline.py', 'flanking_cases.py', 'search_cases.py', 'vendor_tools.py'):
            shutil.copy2(ROOT / 'lib' / name, lib / name)
        invocations = root / 'invocations.log'
        tool = vendor / 'diamond'
        tool.write_text(
            '#!' + sys.executable + '\n'
            'import sys\nfrom pathlib import Path\n'
            f'with open({str(invocations)!r}, "a") as lg: lg.write("RUN\\n")\n'
            'q = Path(sys.argv[1]); out = Path(sys.argv[2])\n'
            'ids = [l[1:].strip() for l in q.read_text().splitlines() if l.startswith(">")]\n'
            'out.write_text("".join(i + "\\thit\\n" for i in ids))\n'
        )
        tool.chmod(0o755)
        q_fa = root / 'queries.faa'
        q_fa.write_text(''.join(f'>prot_{i}\nMKTWMKTW\n' for i in range(25)))
        db = root / 'uniprot.dmnd'
        db.write_text('mockdb')
        out_tsv = root / 'hits.tsv'

        env_clean = {k: v for k, v in os.environ.items() if k != 'HGTSTART_SEARCH_CASES'}
        with patch.object(sc, 'ROOT', root), \
             patch.object(sc, '__file__', str(lib / 'search_cases.py')), \
             patch.dict(os.environ, env_clean, clear=True):
            self.assertTrue(sc.run(q_fa, out_tsv, [str(tool), '{query}', '{output}'], [db], 1, 'sprot'))
        self.assertEqual(len(invocations.read_text().splitlines()), 1)
        self.assertEqual(len(out_tsv.read_text().splitlines()), 25)

    def test_3_multithreaded_proof_many_and_collation_match_serial_byte_for_byte(self):
        import caller_steps as cs
        import family_flow as ff
        import storage_cleanup as scu

        def _build_fixture(workdir: Path):
            (workdir / 'filesdir').mkdir(parents=True)
            (workdir / 'treedir').mkdir(parents=True)
            qid_lines = []
            for i in range(20):
                nid = f'n__{i}@@2234'
                longn = f'Archaea--Euryarchaeota--SpA.P{i}@@2234'
                shortn = f'P{i}'
                qid_lines.append(f'{nid}\t{longn}\t{shortn}\t/in/SpA.faa\t{shortn}\tMULTI\tHOG{i}\tNA\tNA\tTARGET\n')
                (workdir / 'filesdir' / f'{nid}_2refseq_hmm').write_text(f'Query= {nid}\n>n_1@@2\n Score = 100 bits\n')
                (workdir / 'filesdir' / f'{nid}_2refseq_ex').write_text(f'Query= {nid}\n>n_2@@2\n Score = 90 bits\n')
                (workdir / 'filesdir' / f'{nid}.phy.txt').write_text(f'2 4\n{nid} MKTW\nn_1@@2 MKTW\n')
                (workdir / 'filesdir' / f'{nid}.extra').write_text(f'aux-{i}\n')
                (workdir / 'treedir' / f'{longn}.treefile').write_text(f'({longn}:0.1,n_1@@2:0.2);\n')
            (workdir / 'Query_sequences_id.txt').write_text(''.join(qid_lines))
            (workdir / 'Database_sequences_id.txt').write_text('n_1@@2\tBac1@@2\t2\nn_2@@2\tBac2@@2\t2\n')

        w_serial = self.base / 'w_serial'
        w_parallel = self.base / 'w_parallel'
        _build_fixture(w_serial)
        _build_fixture(w_parallel)

        args_s = SimpleNamespace(workdir=str(w_serial), qid_file=str(w_serial / 'Query_sequences_id.txt'),
                                 fls=['/in/SpA.faa'], hid_species={f'P{i}': 'SpA' for i in range(20)},
                                 th=1, pj=1, savestoragespace=False, finalize=False)
        args_p = SimpleNamespace(workdir=str(w_parallel), qid_file=str(w_parallel / 'Query_sequences_id.txt'),
                                 fls=['/in/SpA.faa'], hid_species={f'P{i}': 'SpA' for i in range(20)},
                                 th=8, pj=1, savestoragespace=False, finalize=False)

        with patch.object(scu, '_io_workers', return_value=1):
            cs._step4_collate_unlocked(args_s)
        with patch.object(scu, '_io_workers', return_value=8):
            cs._step4_collate_unlocked(args_p)

        self.assertEqual(
            (w_serial / '.cleanup/collated.json').read_text(),
            (w_parallel / '.cleanup/collated.json').read_text(),
        )

        # Verify publish_merged_evidence reuses already-hashed public proof without double-hashing on GPFS
        pub_dir = self.base / 'pub_dest'
        (pub_dir / '_run').mkdir(parents=True)
        chk_dir = self.base / 'fam_chk'
        chk_dir.mkdir(parents=True)
        outputs = []
        for i in range(12):
            nm = f'n__{i}@@2234_2refseq_merged'
            (pub_dir / '_run' / nm).write_text(f'>n_1@@2\n Score = {150+i} bits\n')
            chk = chk_dir / nm
            chk.write_text('checkpoint')
            outputs.append((chk, pub_dir / 'blastdir' / nm))

        real_digest = scu.digest
        digest_calls = []

        def _counting_digest(path):
            digest_calls.append(os.path.abspath(path))
            return real_digest(path)

        with patch.object(scu, 'digest', side_effect=_counting_digest):
            ff.publish_merged_evidence(pub_dir, outputs, workers=8)
        # Each of the 12 public files must be SHA256-hashed ONCE (12 total), NOT twice (24)!
        self.assertEqual(len(digest_calls), 12)
        ledger = json.loads((pub_dir / '.cleanup/collated.json').read_text())
        self.assertEqual(len(ledger), 12)
        self.assertTrue(all(scu.output_available(str(pub_dir), {'path': k, 'sha256': v['source_sha256']}) for k, v in ledger.items()))


if __name__ == '__main__':
    unittest.main()
