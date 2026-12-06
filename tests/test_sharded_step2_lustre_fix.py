"""Regression suite for dev19.8 sharded Step 2 / Step 3 Lustre fixes:
1. Defect #1: Private per-shard nestedin13c/inferHGT workspace (.step3_shards/caseN)
   eliminating cross-node Lustre lockless append races on HGT_treedir.info.txt(.native.tsv)
   and nestedin13.log, plus deterministic case 1..N global merge into HGT_<stem>.info.txt
   (.native.tsv) and backward compatibility with legacy treedir/HGT_treedir.info.txt & .shard_work.
2. Defect #2: Elimination of O(N_cases * N_scopes) .family_scopes.json metadata storm inside
   is_case_shard while preserving 100% complete EX family augmentation in global --annotate-only
   (plus parallel FamilyEvidence scope loading).
3. Defect #3: Bounded parallel streaming merge_database_ids and bare-leaf tree scanning with
   100% byte-for-byte SHA256 equivalence to single-threaded execution and zero Database_sequences_id.txt
   re-read when trees have no bare leaves.
4. Native family_flow sharded --step 2 (--step2-part prepare|NUMBER|merge and --case N --case-id K).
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
import sqlite3
import struct
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'lib'), str(ROOT / 'tests'), str(ROOT)]

from test_hgt_direction import load_block, taxonomy, write_taxonomy  # noqa: E402
import caller_steps as cs  # noqa: E402
import family_flow as flow  # noqa: E402
import step3_shards  # noqa: E402
from lib.ex_global_families import Catalog, FamilyEvidence, canonical  # noqa: E402
import tree_labels as tl  # noqa: E402


def _sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


class ShardedStep2LustreFixTests(unittest.TestCase):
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
        write_taxonomy(self.db, taxonomy())
        td = self.db / 'routinedatabase/taxdump'
        nodes = (td / 'nodes.dmp').read_text().replace('10\t|\t3', '10\t|\t1000').replace('20\t|\t3', '20\t|\t2000')
        nodes += (
            '1000\t|\t2\t|\tfamily\t|\n'
            '2000\t|\t2\t|\tfamily\t|\n'
            '21\t|\t2000\t|\tgenus\t|\n'
            '203\t|\t21\t|\tspecies\t|\n'
            '204\t|\t21\t|\tspecies\t|\n'
        )
        (td / 'nodes.dmp').write_text(nodes)
        with (td / 'names.dmp').open('a') as nf:
            nf.write(
                '1000\t|\tDonorFam\t|\t\t|\tscientific name\t|\n'
                '2000\t|\tHostFam\t|\t\t|\tscientific name\t|\n'
                '21\t|\tHostAlt\t|\t\t|\tscientific name\t|\n'
                '203\t|\tHost_ref\t|\t\t|\tscientific name\t|\n'
                '204\t|\tHost_spB\t|\t\t|\tscientific name\t|\n'
            )

    def _setup_ex_family_db_and_scopes(self, workdir: Path, query_rows: list[list[str]], extra_scopes: int = 70):
        """Create a cryptographically valid EX global family catalog in self.db + .family_scopes.json in workdir."""
        bucket = 'Bacteria--DonorPhylum'
        ex_sub = self.db / 'exclude/subdb'
        listing = ex_sub / 'subdb_list.txt'
        dmnd = ex_sub / f'sub_{bucket}.faa.dmnd'
        if not (self.db / 'ex_global_family_registry.json').is_file():
            ex_sub.mkdir(parents=True, exist_ok=True)
            listing_bytes = f'{bucket}\t2\n'.encode()
            listing.write_bytes(listing_bytes)
            dmnd.write_bytes(b'DMND')

            src_manifest_bytes = json.dumps({'schema': 1, 'buckets': [{'bucket': bucket}]}, sort_keys=True).encode()
            (self.db / 'ex_dataset_manifest.json').write_bytes(src_manifest_bytes)
            src_sha = _sha256_bytes(src_manifest_bytes)

            fam_root = self.db / 'ex_global_families_root'
            u32_dir = fam_root / 'mapping' / bucket
            u32_dir.mkdir(parents=True, exist_ok=True)
            u32_bytes = struct.pack('<II', 0, 7)
            (u32_dir / 'raw_to_family.u32').write_bytes(u32_bytes)

            report_obj = {
                'status': 'COMPLETE',
                'families': 10,
                'family_prefix': 'EXF30_20261126_',
                'source_manifest_sha256': src_sha,
                'mapping': [{
                    'bucket': bucket,
                    'files': {'raw_to_family.u32': {'bytes': len(u32_bytes), 'sha256': _sha256_bytes(u32_bytes)}},
                }],
            }
            report_bytes = (json.dumps(report_obj, sort_keys=True, indent=2) + '\n').encode()
            (fam_root / 'final_report.json').write_bytes(report_bytes)
            report_ref = {'bytes': len(report_bytes), 'sha256': _sha256_bytes(report_bytes)}
            (fam_root / 'run.done.json').write_text(json.dumps({'report': report_ref, 'families': 10}) + '\n')

            reg = {
                'schema': 1,
                'root': 'ex_global_families_root',
                'source_manifest_sha256': src_sha,
                'bucket_indices': {bucket: 1},
                'report': report_ref,
            }
            (self.db / 'ex_global_family_registry.json').write_text(json.dumps(reg, indent=2) + '\n')

        listing_bytes = listing.read_bytes()
        src_sha = _sha256_bytes((self.db / 'ex_dataset_manifest.json').read_bytes())
        dmnd_st = dmnd.stat()

        scopes_root = self.base / ('scopes_' + workdir.parent.name + '_' + workdir.name)
        scopes_root.mkdir(parents=True, exist_ok=True)
        scope_paths = []
        all_rows = list(query_rows)
        for idx in range(extra_scopes):
            flk_nid = f'n__9{idx:03d}@@201'
            flk_row = [flk_nid, f'Viridiplantae--Chlorophyta--Host_sp.flk{idx}@@201', f'flk_{idx}',
                       str(self.base / 'SpeciesA.faa'), f'flk_{idx}', 'MULTISEQS', 'NA', 'NA', 'NA', 'FLANKING']
            all_rows.append(flk_row)
            (workdir / 'filesdir' / flk_nid).write_text(f'>{flk_nid}\n' + 'MKTW' * 15 + '\n')

        cs.write_qid(str(workdir / 'Query_sequences_id.txt'), all_rows)

        for idx, row in enumerate(all_rows):
            sdir = scopes_root / f'scope_{idx:04d}'
            (sdir / 'filesdir').mkdir(parents=True, exist_ok=True)
            (sdir / 'groups').mkdir(parents=True, exist_ok=True)
            cs.write_qid(str(sdir / 'Query_sequences_id.txt'), [row])
            seq = 'MKTW' * 15
            (sdir / 'filesdir' / row[0]).write_text(f'>{row[0]}\n{seq}\n')
            if row[9] != 'FLANKING':
                (sdir / 'groups/groups.tsv').write_text(f'0\t{row[0]}\t{row[0]}\t{idx}\n')
                token = 'Q00000000'
                qid_bytes = (sdir / 'Query_sequences_id.txt').read_bytes()
                base_receipt = {
                    'query_annotations_sha256': _sha256_bytes(qid_bytes),
                    'database': {
                        'engine': 'diamond',
                        'scheduling_version': 2,
                        'batch_size': 64,
                        'dataset_manifest_sha256': src_sha,
                        'bucket_list': _sha256_bytes(listing_bytes),
                        'files': [[dmnd.name, dmnd_st.st_size, dmnd_st.st_mtime_ns]],
                    },
                }
                fp = _sha256_bytes(json.dumps(base_receipt, sort_keys=True).encode())
                inp = dict(
                    base_receipt,
                    fingerprint=fp,
                    representatives=[{
                        'gid': 0, 'token': token, 'rep': row[0], 'members': [row[0]],
                        'src_hog_gid': idx, 'header': '>' + row[0], 'sequence_sha256': _sha256_bytes(seq.encode()),
                    }],
                )
                (sdir / '.step2_inputs.json').write_text(json.dumps(inp))
                cdir = sdir / '.exdb_step2' / fp
                bdir = cdir / 'batch00000'
                res_dir = bdir / '.bucket_results' / bucket / 'hits'
                res_dir.mkdir(parents=True, exist_ok=True)
                (cdir / 'plan.json').write_text(json.dumps({'fingerprint': fp, 'query_count': 1, 'batch_size': 64}))
                (bdir / 'queries.faa').write_text(f'>{token}\n{seq}\n')
                hit_line = f'{token}\t60\tn_20261031001000000001@@101\t60\t85.0\t60\t1e-25\t110.0\n'.encode()
                (res_dir / f'{token}.tsv').write_bytes(hit_line)
                comp = {
                    'schema': 2,
                    'query_sizes': {token: len(hit_line)},
                    'query_sha256': {token: _sha256_bytes(hit_line)},
                }
                (bdir / '.bucket_results' / bucket / 'complete.json').write_text(json.dumps(comp))
            scope_paths.append(str(sdir))

        (workdir / '.family_scopes.json').write_text(json.dumps(scope_paths))
        return scope_paths

    def _build_multispecies_global_fixture(self, root_parent: Path, with_ex_scopes: bool = True) -> tuple[Path, SimpleNamespace]:
        """Build a `<root_parent>/global` directory mirroring `.hgtstart6/global` for 2 species & 4 target genes."""
        root_parent.mkdir(parents=True, exist_ok=True)
        work = root_parent / 'global'
        (work / 'treedir').mkdir(parents=True)
        (work / 'filesdir').mkdir(parents=True)
        (work / 'groups').mkdir(parents=True)

        sp_a_faa = root_parent / 'SpeciesA.faa'
        sp_b_faa = root_parent / 'SpeciesB.faa'
        sp_a_fna = root_parent / 'SpeciesA.fna'
        sp_b_fna = root_parent / 'SpeciesB.fna'
        sp_a_gff = root_parent / 'SpeciesA.gff3'
        sp_b_gff = root_parent / 'SpeciesB.gff3'

        cds_seq = 'ATG' + 'AAA' * 45 + 'TAA'
        prot_seq = 'M' + 'K' * 45
        sp_a_fna.write_text('>chrA\n' + cds_seq * 10 + '\n')
        sp_b_fna.write_text('>chrB\n' + cds_seq * 10 + '\n')

        # 2 target genes + 1 core gene per species (nofilter=True keeps genomic filter deterministic & fast)
        sp_a_genes = ['spA_g1', 'spA_g2', 'spA_core']
        sp_b_genes = ['spB_g1', 'spB_g2', 'spB_core']
        sp_a_faa.write_text(''.join(f'>{g}\n{prot_seq}\n' for g in sp_a_genes))
        sp_b_faa.write_text(''.join(f'>{g}\n{prot_seq}\n' for g in sp_b_genes))

        for gff_p, chrom, genes in [(sp_a_gff, 'chrA', sp_a_genes), (sp_b_gff, 'chrB', sp_b_genes)]:
            lines = []
            for idx, g in enumerate(genes):
                s = idx * 150 + 1
                e = s + 140
                lines.append(f'{chrom}\t.\tgene\t{s}\t{e}\t.\t+\t.\tID=gene_{g}')
                lines.append(f'{chrom}\t.\tmRNA\t{s}\t{e}\t.\t+\t.\tID=mrna_{g};Parent=gene_{g}')
                lines.append(f'{chrom}\t.\tCDS\t{s}\t{e}\t.\t+\t0\tID=cds_{g};Parent=mrna_{g};protein_id={g}')
            gff_p.write_text('\n'.join(lines) + '\n')

        for sp_stem, core_id in [('SpeciesA', 'spA_core'), ('SpeciesB', 'spB_core')]:
            sp_d = work / (sp_stem + '_dir')
            sp_d.mkdir(exist_ok=True)
            (sp_d / 'COREids.txt').write_text(core_id + '\n')

        og = root_parent / 'outgroup.txt'
        og.write_text('Out--o2@@401\n')

        targets = [
            ('n__1@@201', 'Viridiplantae--Chlorophyta--Host_sp.spA_g1@@201', 'spA_g1', str(sp_a_faa), 'HOG:A1'),
            ('n__2@@201', 'Viridiplantae--Chlorophyta--Host_sp.spA_g2@@201', 'spA_g2', str(sp_a_faa), 'NA'),
            ('n__3@@204', 'Viridiplantae--Chlorophyta--Host_spB.spB_g1@@204', 'spB_g1', str(sp_b_faa), 'HOG:B1'),
            ('n__4@@204', 'Viridiplantae--Chlorophyta--Host_spB.spB_g2@@204', 'spB_g2', str(sp_b_faa), 'NA'),
        ]
        qid_rows = []
        group_lines = []
        for gi, (nid, long_id, hid, fl_p, hog) in enumerate(targets):
            qid_rows.append([nid, long_id, hid, fl_p, hid, 'MULTISEQS', hog, 'NA', 'NA', 'TARGET'])
            (work / 'filesdir' / nid).write_text(f'>{nid} {hid}\n{prot_seq}\n')
            group_lines.append(f'{gi}\t{nid}\t{nid}\t{gi}\n')

            partner_tax = '202' if '201' in nid else '201'
            tree_text = (
                f'(Out--o2@@401:1.0,(Viridiplantae--Chlorophyta--Host_ref.ref@@203:0.8,'
                f'(Bacteria--Donor--d3.a3@@103:0.2,(Bacteria--Donor--d1.a1@@101:0.2,'
                f'(Bacteria--Donor--d2.a2@@102:0.2,({long_id}:0.1,'
                f'Viridiplantae--Chlorophyta--Host_b.b@@{partner_tax}:0.1)95:0.2)95:0.2)95:0.2)95:0.4)95:0.5);'
            )
            (work / 'treedir' / (long_id + '.treefile')).write_text(tree_text + '\n')
            blast = ''.join(
                f'>{bnid}\n Score = {sc} bits (100), Expect = {ev}\n'
                for bnid, sc, ev in [
                    ('n__101@@101', 125, '1e-60'),
                    ('n__102@@102', 115, '1e-55'),
                    ('n__103@@103', 105, '1e-50'),
                    ('n__203@@203', 35, '1e-6'),
                    ('n__202@@202', 70, '1e-20'),
                ]
            )
            (work / 'filesdir' / f'{nid}_2refseq_merged').write_text(blast)

        (work / 'groups/groups.tsv').write_text(''.join(group_lines))
        cs.write_qid(str(work / 'Query_sequences_id.txt'), qid_rows)

        db_mappings = [
            ('n__101@@101', 'Bacteria--Donor--d1.a1@@101'),
            ('n__102@@102', 'Bacteria--Donor--d2.a2@@102'),
            ('n__103@@103', 'Bacteria--Donor--d3.a3@@103'),
            ('n__203@@203', 'Viridiplantae--Chlorophyta--Host_ref.ref@@203'),
            ('n__202@@202', 'Viridiplantae--Chlorophyta--Host_b.b@@202'),
            ('n__209@@201', 'Viridiplantae--Chlorophyta--Host_b.b@@201'),
            ('n__401@@401', 'Out--o2@@401'),
        ]
        (work / 'Database_sequences_id.txt').write_text(''.join(f'{a}\t{b}\n' for a, b in db_mappings))
        (work / '.hgtstart_step0.json').write_text(json.dumps({'flank_locus_policy': cs.FLANK_LOCUS_POLICY}))

        if with_ex_scopes:
            self._setup_ex_family_db_and_scopes(work, qid_rows, extra_scopes=68)

        all_rows = cs.read_qid(str(work / 'Query_sequences_id.txt'))
        args = SimpleNamespace(
            workdir=str(work),
            db=str(self.db),
            fl=f'{sp_a_faa},{sp_b_faa}',
            fls=[str(sp_a_faa), str(sp_b_faa)],
            id='201,204',
            ids=['201', '204'],
            gnm=f'{sp_a_fna},{sp_b_fna}',
            gnms=[str(sp_a_fna), str(sp_b_fna)],
            gff3=f'{sp_a_gff},{sp_b_gff}',
            gtf=None,
            gff=None,
            gff_flag='gff3',
            gffs=[str(sp_a_gff), str(sp_b_gff)],
            qid_file=str(work / 'Query_sequences_id.txt'),
            groups_tsv=str(work / 'groups/groups.tsv'),
            target_resolved=all_rows[0][0],
            singleseq_mode=False,
            nofilter=True,
            donor='Bacteria',
            optional='Viridiplantae',
            cutoff=70.0,
            ignore='Out',
            root_method='outgroup',
            root_outgroup=str(og),
            root_window=0.05,
            gtdb_tip_taxa=None,
            timetree_dir=None,
            direction_outgroup_assist=False,
            direction_local_dtl=False,
            ssnode=1,
            asnode=1,
            outgroupsize=1,
            minimalReceptorNumber=0,
            minimalDonorNumber=0,
            minAI=0.0,
            minHU=0.0,
            minHBL=0.0,
            minCH=0.0,
            taxonresolution=3,
            flank_n=1,
            fat=False,
            th=2,
            pj=1,
            sst='diamond',
            tt=None,
            py=100,
            cs=50,
            sf=10,
            timehgt=False,
            force=False,
            case=0,
            case_id=0,
            step='3',
            hid_species={r[2]: Path(r[3]).stem for r in all_rows},
            mode_tag='multiseqs',
        )
        return work, args

    def test_1_concurrent_shards_zero_shared_writes_and_exact_single_node_equivalence(self):
        work_single, args_single = self._build_multispecies_global_fixture(self.base / 'run_single', with_ex_scopes=True)
        work_shard, args_shard = self._build_multispecies_global_fixture(self.base / 'run_sharded', with_ex_scopes=True)

        env_patch = dict(os.environ)
        # Ensure bundled/compiled nestedin13c is found via PATH if testing on custom build
        env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')

        with patch.dict(os.environ, env_patch):
            # 1) Single-node reference run
            cs.step3_inferhgt(args_single)
            cs.distribute_results(args_single)

            # 2) Concurrent 4-shard run (4 threads launching real subprocesses in parallel!)
            def _run_one_shard(cid: int):
                a = SimpleNamespace(**vars(args_shard))
                a.step = '3'
                a.case = 4
                a.case_id = cid
                a.th = 1
                cs.mark_case_start(str(work_shard), 3, cid, command=f'shard-{cid}')
                cs.step3_inferhgt(a)
                cs.mark_case_done(str(work_shard), 3, cid)

            with ThreadPoolExecutor(max_workers=4) as pool:
                futs = [pool.submit(_run_one_shard, cid) for cid in (1, 2, 3, 4)]
                for f in futs:
                    f.result()

            # Defect #1 verification: ZERO shared files written inside global treedir/ or global root during shard phase!
            self.assertFalse((work_shard / 'treedir/HGT_treedir.info.txt').exists())
            self.assertFalse((work_shard / 'treedir/HGT_treedir.info.txt.native.tsv').exists())
            self.assertFalse((work_shard / 'treedir/nestedin13.log').exists())
            self.assertFalse((work_shard / 'HGT_global.info.txt').exists())

            # Defect #2 verification: ZERO per-shard EX family side tables created during is_case_shard!
            self.assertFalse((work_shard / 'ex_families').exists())

            # Each shard wrote strictly into .step3_shards/case{1..4}/
            for cid in (1, 2, 3, 4):
                sroot = work_shard / '.step3_shards' / f'case{cid}'
                self.assertTrue((sroot / f'HGT_case{cid}.info.txt').is_file())
                self.assertTrue((sroot / f'HGT_case{cid}.info.txt.native.tsv').is_file())
                self.assertTrue(any(p.name.endswith('.trees') for p in sroot.iterdir()))

            # 3) Global merge_step3 (--annotate-only + S4a + Swiss-Prot + filter + global EX families + dedup)
            args_merge = SimpleNamespace(**vars(args_shard))
            args_merge.step = '4'
            args_merge.case = 4
            args_merge.case_id = 0
            args_merge.th = 4
            cs.merge_step3(args_merge)
            cs.distribute_results(args_merge)

            # Verify global HGT_global.info.txt, .native.tsv, HGT_final_info.txt, HGT_events.txt, and EX families!
            self.assertTrue((work_shard / 'HGT_global.info.txt').is_file())
            self.assertTrue((work_shard / 'HGT_global.info.txt.native.tsv').is_file())
            self.assertTrue((work_shard / 'ex_families').is_dir())

            def _read_tsv_by_gene(path: Path):
                with path.open() as f:
                    rows = list(csv.DictReader(f, delimiter='\t'))
                key = '#GeneName' if rows and '#GeneName' in rows[0] else 'GeneName'
                return {r[key]: r for r in rows}

            single_final = _read_tsv_by_gene(work_single / 'HGT_final_info.txt')
            shard_final = _read_tsv_by_gene(work_shard / 'HGT_final_info.txt')
            self.assertEqual(set(shard_final), set(single_final))
            self.assertEqual(len(shard_final), 4)

            for gene, s_row in single_final.items():
                m_row = shard_final[gene]
                for col in ('Shortname', 'Role', 'DonorNode', 'ReceptorNode', 'NodeLevel',
                            'DirectionMethod', 'DirectionStatus', 'OGFamily', 'FamilySource', 'EXFamilyStatus'):
                    self.assertEqual(m_row[col], s_row[col], f'Mismatch on {gene} column {col}')
                self.assertEqual(m_row['Role'], 'asReceptor')
                # RootedTree file must exist in HGT_direction/ for downstream timeHGT & report!
                self.assertTrue(m_row['RootedTree'].startswith('HGT_direction/'))
                self.assertTrue((work_shard / m_row['RootedTree']).is_file())

            # Check native HOG vs EXF fallback in HGT_final_info.txt!
            by_short = {r['Shortname']: r for r in shard_final.values()}
            self.assertEqual(by_short['spA_g1']['FamilySource'], 'HOG')
            self.assertEqual(by_short['spA_g1']['OGFamily'], 'HOG:A1')
            self.assertEqual(by_short['spA_g2']['FamilySource'], 'EXF')
            self.assertEqual(by_short['spA_g2']['OGFamily'], 'EXF30_20261126_000000007')
            self.assertEqual(by_short['spB_g2']['FamilySource'], 'EXF')
            self.assertEqual(by_short['spB_g2']['OGFamily'], 'EXF30_20261126_000000007')

            self.assertEqual(
                (work_shard / 'HGT_events.txt').read_text(),
                (work_single / 'HGT_events.txt').read_text(),
            )

            # 4) Verify per_species_args + step4_codonusage works cleanly after sharded merge
            for si, stem in enumerate(cs.species_stems(args_merge)):
                sp = cs.per_species_args(args_merge, si, stem)
                self.assertEqual((sp.case, sp.case_id), (0, 0))
                sp_info = _read_tsv_by_gene(Path(sp.workdir) / 'HGT_final_info.txt')
                self.assertEqual(len(sp_info), 2)
                # Mock codonUsage block call to confirm merge_step3(sp) inside step4_codonusage does not fail
                with patch.object(cs, 'run') as mock_cu:
                    cs.step4_codonusage(sp)
                    mock_cu.assert_called_once()

    def test_2_parallel_family_evidence_fingerprint_identical_to_single_thread(self):
        work, _ = self._build_multispecies_global_fixture(self.base / 'fe_par', with_ex_scopes=True)
        catalog = Catalog(str(self.db))
        ev1 = FamilyEvidence(work, catalog, threads=1)
        ev8 = FamilyEvidence(work, catalog, threads=8)
        self.assertGreaterEqual(len(ev1.scopes), 72)
        self.assertEqual(ev1.fingerprint, ev8.fingerprint)
        self.assertEqual(ev1.route, ev8.route)

    def test_3_legacy_treedir_info_and_shard_work_backward_compatibility(self):
        # Case A: Legacy dev19.7 layout where nestedin13c wrote into treedir/HGT_treedir.info.txt
        legacy = self.base / 'legacy_global'
        (legacy / 'treedir').mkdir(parents=True)
        (legacy / 'treedir/HGT_treedir.info.txt').write_text(
            step3_shards.DEFAULT_INFO_HEADER + '\n'
            'Gene1@@201\tasReceptor\tBacteria\tNA\tViridiplantae\tNA\td1\tr1\t50(90)\t80(95)\t1.2(90)\t1\n'
        )
        (legacy / 'treedir/HGT_treedir.info.txt.native.tsv').write_text('#GeneName\tnative\nGene1@@201\tval\n')
        res_leg = step3_shards.collate_step3_shards(legacy)
        self.assertEqual(res_leg['mode'], 'legacy_treedir')
        self.assertTrue((legacy / 'HGT_legacy_global.info.txt').is_file())
        self.assertIn('Gene1@@201\tasReceptor', (legacy / 'HGT_legacy_global.info.txt').read_text())
        self.assertTrue((legacy / 'HGT_legacy_global.info.txt.native.tsv').is_file())

        # Case B: .shard_work/case1..3 deterministic numeric ordering (1, 2, 10 — not lexicographic 1, 10, 2!)
        sw = self.base / 'global'
        for cid in (10, 2, 1):
            cdir = sw / '.shard_work' / f'case{cid}'
            cdir.mkdir(parents=True)
            (cdir / f'HGT_case{cid}.info.txt').write_text(
                step3_shards.DEFAULT_INFO_HEADER + f'\nGene_{cid}@@201\tasReceptor\tB\tNA\tV\tNA\td\tr\t1(1)\t1(1)\t1(1)\t1\n'
            )
        res_sw = step3_shards.collate_step3_shards(sw)
        self.assertTrue(res_sw['collated'])
        merged_genes = [
            ln.split('\t')[0]
            for ln in (sw / 'HGT_global.info.txt').read_text().splitlines()
            if ln.strip() and not ln.startswith('#')
        ]
        self.assertEqual(merged_genes, ['Gene_1@@201', 'Gene_2@@201', 'Gene_10@@201'])

        # Second call when unchanged is an instant idempotent no-op
        res_sw2 = step3_shards.collate_step3_shards(sw)
        self.assertFalse(res_sw2['collated'])
        self.assertTrue(res_sw2['up_to_date'])

    def test_4_merge_database_ids_200_scopes_and_130_trees_byte_for_byte_equivalence(self):
        scopes_dir = self.base / 'many_scopes'
        scopes = []
        for i in range(200):
            s = scopes_dir / f's_{i:04d}'
            s.mkdir(parents=True)
            # Cross-block primary override: scope 150 defines primary for nid_shared_{i%25}
            prim_lines = [f'n__p{i}_{k}@@101\tBacteria--Donor--d1.p{i}_{k}@@101\n' for k in range(3)]
            if i >= 140:
                prim_lines.append(f'n__shared_{i - 140}@@102\tBacteria--Donor--d2.PRIMARY_{i - 140}@@102\n')
            (s / 'primary.tsv').write_text(''.join(prim_lines))

            db_lines = [
                f'n__shared_{i % 60}@@102\tBacteria--Donor--d2.EXTRA_FROM_{i}@@102\n',
                f'n__sup_{200 - i}_{i % 7}@@103\tBacteria--Donor--d3.sup_{i}@@103\n',
            ]
            (s / 'Database_sequences_id.txt').write_text(''.join(db_lines))
            scopes.append(s)

        qid_file = self.base / 'qid_200.txt'
        qid_file.write_text('n__q1@@201\tViridiplantae--Chlorophyta--Host_sp.q1@@201\tq1\tsp.faa\n')

        def _make_treedir(tag: str) -> Path:
            tdir = self.base / f'trees_{tag}'
            tdir.mkdir(parents=True)
            for ti in range(130):
                qname = f'Viridiplantae--Chlorophyta--Host_sp.g{ti:03d}@@201'
                if ti % 3 == 0:
                    # Bare leaf needing taxonomy backfill + bare leaf already in Database_sequences_id.txt
                    nwk = f'({qname}:0.1,(n_880{ti}@@101:0.2,n__p{ti}_0@@101:0.2)90:0.3);'
                else:
                    nwk = f'({qname}:0.1,(Bacteria--Donor--d1.x{ti}@@101:0.2,Out--o2@@401:0.4)90:0.3);'
                (tdir / f'{qname}.treefile').write_text(nwk + '\n')
            return tdir

        td_seq = _make_treedir('seq')
        td_par = _make_treedir('par')
        out_seq = self.base / 'dbid_seq.txt'
        out_par = self.base / 'dbid_par.txt'

        stats_seq = flow.merge_database_ids(scopes, out_seq, treedir=td_seq, dbpath=str(self.db), qid_file=qid_file, threads=1)
        stats_par = flow.merge_database_ids(scopes, out_par, treedir=td_par, dbpath=str(self.db), qid_file=qid_file, threads=8)

        self.assertEqual(stats_seq, stats_par)
        self.assertGreater(stats_par['bare_nids_backfilled'], 40)
        self.assertGreater(stats_par['trees_updated'], 40)
        self.assertEqual(_sha256_bytes(out_seq.read_bytes()), _sha256_bytes(out_par.read_bytes()))

        for tf_s in sorted(td_seq.glob('*.treefile')):
            tf_p = td_par / tf_s.name
            self.assertEqual(_sha256_bytes(tf_s.read_bytes()), _sha256_bytes(tf_p.read_bytes()), tf_s.name)

        # Verify zero Database_sequences_id.txt reads when no bare leaves remain in treedir!
        def _forbid_open(*_a, **_kw):
            raise AssertionError('dbid_path should NOT be opened when treedir has zero bare leaves!')

        with patch.object(Path, 'open', side_effect=AssertionError('unexpected open')) as _:
            pass
        # Specifically poison out_par by replacing with a directory or checking via mock on dbid_path:
        unreadable_sentinel = self.base / 'never_opened_dbid.txt'
        unreadable_sentinel.write_text('sentinel\n')
        orig_open = Path.open

        def _guarded_open(path_obj, *a, **kw):
            if Path(path_obj).resolve() == unreadable_sentinel.resolve():
                raise AssertionError('Database_sequences_id.txt was opened despite zero bare leaves!')
            return orig_open(path_obj, *a, **kw)

        with patch.object(Path, 'open', _guarded_open):
            stats_cached = tl.backfill_bare_tree_leaves(td_par, unreadable_sentinel, str(self.db), threads=8)
        self.assertEqual(stats_cached['trees_scanned'], 130)
        self.assertEqual(stats_cached['trees_updated'], 0)
        self.assertEqual(stats_cached['bare_nids_backfilled'], 0)

    def test_5_native_family_flow_sharded_step2_prepare_workers_and_merge(self):
        """Verify family_flow.run supports native --step 2 --case 4 (--step2-part prepare / --case-id 1..4 / merge)
        even when Step 1 was prepared with case_n=2!
        """
        wroot = self.base / 'ff_sharded_s2'
        state = wroot / '.hgtstart6'
        prep = state / 'prepared'
        (prep / 'filesdir').mkdir(parents=True)
        (prep / 'groups').mkdir(parents=True)

        faa = self.base / 'sp1.faa'
        fna = self.base / 'sp1.fna'
        gff = self.base / 'sp1.gff3'
        prot_seq = 'M' + 'A' * 45
        faa.write_text(''.join(f'>g{i}\n{prot_seq}\n' for i in range(1, 5)))
        fna.write_text('>c1\n' + ('ATG' + 'GCT' * 45 + 'TAA') * 6 + '\n')
        gff.write_text('\n'.join(
            f'c1\t.\tgene\t{i*150+1}\t{i*150+140}\t.\t+\t.\tID=gene{i}\n'
            f'c1\t.\tmRNA\t{i*150+1}\t{i*150+140}\t.\t+\t.\tID=mrna{i};Parent=gene{i}\n'
            f'c1\t.\tCDS\t{i*150+1}\t{i*150+140}\t.\t+\t0\tID=cds{i};Parent=mrna{i};protein_id=g{i}'
            for i in range(1, 5)
        ) + '\n')
        (prep / 'COREids.txt').write_text('g4\n')

        qid_rows = [
            [f'n__{i}@@201', f'Viridiplantae--Chlorophyta--Host_sp.g{i}@@201', f'g{i}',
             str(faa), f'g{i}', 'SINGLEGENOME', f'HOG:{(i-1)//2}', 'NA', 'NA', 'TARGET']
            for i in range(1, 5)
        ]
        cs.write_qid(str(prep / 'Query_sequences_id.txt'), qid_rows)
        for r in qid_rows:
            (prep / 'filesdir' / r[0]).write_text(f'>{r[0]}\n{prot_seq}\n')

        # 2 Step 1 families (2 genes each) -> Step 1 case_n = 2
        families = [('HOG:0', ['n__1@@201', 'n__2@@201']), ('HOG:1', ['n__3@@201', 'n__4@@201'])]
        for gid, (_h, members) in enumerate(families):
            fdir = state / 'families' / str(gid)
            (fdir / 'filesdir').mkdir(parents=True)
            (fdir / 'treedir').mkdir(parents=True)
            (fdir / 'groups').mkdir(parents=True)
            local_rows = [r for r in qid_rows if r[0] in members]
            cs.write_qid(str(fdir / 'Query_sequences_id.txt'), local_rows)
            outs = []
            g_lines = []
            for mi, r in enumerate(local_rows):
                rel_m = f'filesdir/{r[0]}_2refseq_merged'
                (fdir / rel_m).write_text('>n__101@@101\n Score = 110 bits (100), Expect = 1e-40\n')
                rel_t = f'treedir/{r[1]}.treefile'
                (fdir / rel_t).write_text(
                    f'(Out--o2@@401:1.0,(Viridiplantae--Chlorophyta--Host_ref.ref@@203:0.8,'
                    f'(Bacteria--Donor--d1.a1@@101:0.2,({r[1]}:0.1,Bacteria--Donor--d2.a2@@102:0.1)95:0.2)95:0.3)95:0.4);\n'
                )
                outs.extend([rel_m, rel_t])
                g_lines.append(f'{mi}\t{r[0]}\t{r[0]}\t0\n')
            (fdir / 'groups/groups.tsv').write_text(''.join(g_lines))
            (fdir / 'Database_sequences_id.txt').write_text(
                'n__101@@101\tBacteria--Donor--d1.a1@@101\n'
                'n__102@@102\tBacteria--Donor--d2.a2@@102\n'
                'n__203@@203\tViridiplantae--Chlorophyta--Host_ref.ref@@203\n'
                'n__401@@401\tOut--o2@@401\n'
            )
            (fdir / 'outputs.json').write_text(json.dumps({'outputs': outs}))

        flow.atomic(flow.receipt(wroot, 0), 'DONE\n')
        flow.atomic(flow.receipt(wroot, 1, 1), 'DONE\n')
        flow.atomic(flow.receipt(wroot, 1, 2), 'DONE\n')

        def _make_args(step='2', case=4, case_id=0, step2_part=None):
            ns = SimpleNamespace(
                workdir=str(wroot), db=str(self.db), fl=str(faa), id='201',
                gnm=str(fna), gff3=str(gff), gtf=None, gff=None,
                qid_file=str(wroot / 'Query_sequences_id.txt'),
                groups_tsv=str(wroot / 'groups/groups.tsv'),
                target_resolved='', singleseq_mode=False, nofilter=True,
                donor='Bacteria', optional='Viridiplantae', cutoff=70.0, ignore='Out',
                root_method='mad', root_outgroup=None, root_window=0.05,
                gtdb_tip_taxa=None, timetree_dir=None,
                direction_outgroup_assist=False, direction_local_dtl=False,
                ssnode=1, asnode=1, outgroupsize=1, minimalReceptorNumber=0, minimalDonorNumber=0,
                minAI=0.0, minHU=0.0, minHBL=0.0, minCH=0.0, taxonresolution=3, flank_n=1,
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

        # 1) --step 2 --case 4 --step2-part prepare (even though Step 1 had case_n=2!)
        flow.run(_make_args(step='2', case=4, case_id=0, step2_part='prepare'), 'singlegenome', lambda _: None)
        self.assertTrue((state / 'step2_sharded.json').is_file())
        self.assertTrue((wroot / 'case_commands/step2.shards.sh').is_file())
        self.assertTrue((wroot / 'case_commands/step2.merge.sh').is_file())

        # --check-step 2 reports 0/4 shards DONE
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = flow.check_step(['--check-step', '2', '--workdir', str(wroot)])
        self.assertEqual(rc, 1)
        self.assertIn('0/4 shards DONE', buf.getvalue())

        # Merge before shards finish must block and emit missing_commands.sh
        with self.assertRaisesRegex(ValueError, 'Step 2 shards incomplete; missing cases: 1,2,3,4'):
            flow.run(_make_args(step='2', case=4, case_id=0, step2_part='merge'), 'singlegenome', lambda _: None)
        self.assertTrue((wroot / '.progress/step2/missing_commands.sh').is_file())

        # 2) Run all 4 shards concurrently (1..4)
        env_patch = dict(os.environ)
        env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')
        with patch.dict(os.environ, env_patch):
            with ThreadPoolExecutor(max_workers=4) as pool:
                futs = [
                    pool.submit(flow.run, _make_args(step='2', case=4, case_id=cid), 'singlegenome', lambda _: None)
                    for cid in (1, 2, 3, 4)
                ]
                for f in futs:
                    f.result()

            # 3) Finalize via --step 2 --case 4 (mocking post-step3 blocks codonusage/compare/intron/visualization)
            with patch.object(cs, 'step4_codonusage'), \
                 patch.object(cs, 'step4_compare'), \
                 patch.object(cs, 'step4_intron'), \
                 patch.object(cs, 'step5_visualization'):
                flow.run(_make_args(step='2', case=4, case_id=0), 'singlegenome', lambda _: None)

        self.assertTrue(flow.done(flow.receipt(wroot, 2)))
        self.assertTrue((wroot / 'results').is_symlink())
        self.assertTrue((wroot / 'results/HGT_global.info.txt').is_file())
        self.assertTrue((wroot / 'results/HGT_final_info.txt').is_file())
        buf2 = io.StringIO()
        with contextlib.redirect_stdout(buf2):
            rc2 = flow.check_step(['--check-step', '2', '--workdir', str(wroot)])
        self.assertEqual(rc2, 0)
        self.assertIn('1/1 DONE', buf2.getvalue())

    def test_6_direct_inferhgt_cli_case_and_case_id_isolated_into_step3_shards(self):
        work, args = self._build_multispecies_global_fixture(self.base / 'direct_cli', with_ex_scopes=False)
        infer_bin = str(ROOT / 'blocks/inferHGT')
        base_cmd = [
            sys.executable, infer_bin,
            '-dbpath', str(self.db),
            '-pp', str(work),
            '-gnm', args.gnm,
            '-fl', args.fl,
            '-gff3', args.gff3,
            '-target', args.target_resolved,
            '--nofilter',
            '-don', 'Bacteria', '-opt', 'Viridiplantae', '-cut', '70.0', '-ign', 'Out',
            '-ssn', '1', '-asn', '1', '-ogs', '1', '-mrn', '0', '-mdn', '0',
            '--root-method', 'outgroup', '--root-outgroup', args.root_outgroup,
            '-thd', '1',
        ]
        env_patch = dict(os.environ)
        env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')

        for cid in (1, 2):
            r = subprocess.run([*base_cmd, '--case', '2', '--case-id', str(cid)], env=env_patch, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stderr + '\n' + r.stdout)

        self.assertFalse((work / 'HGT_global.info.txt').exists())
        self.assertTrue((work / '.step3_shards/case1/HGT_case1.info.txt').is_file())
        self.assertTrue((work / '.step3_shards/case2/HGT_case2.info.txt').is_file())

        r_ann = subprocess.run([*base_cmd, '--annotate-only'], env=env_patch, capture_output=True, text=True)
        self.assertEqual(r_ann.returncode, 0, r_ann.stderr + '\n' + r_ann.stdout)
        self.assertTrue((work / 'HGT_global.info.txt').is_file())
        self.assertTrue((work / 'HGT_final_info.txt').is_file())
        with (work / 'HGT_final_info.txt').open() as f:
            final_rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(len(final_rows), 4)
        self.assertTrue(all(r['Role'] == 'asReceptor' for r in final_rows))


if __name__ == '__main__':
    unittest.main(verbosity=2)
