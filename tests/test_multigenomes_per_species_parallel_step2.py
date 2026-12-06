"""End-to-end regression tests for dev19.9:
1) Guaranteed complete per-species `<stem>_dir/HGT_final_info.txt` for 100% of input species
   in `multigenomes` and `multiseqs` (including 0-HGT species, 0-HGT runs, and identical
   Shortname disambiguation across species), with identical headers/column counts to global
   `HGT_final_info.txt` (S4a direction columns + EX global family columns + metadata columns).
2) Multi-node distributed per-species Step 2 execution (`prepare -> 1..N -> [flank:1..M ->]
   annotate -> species:1..M -> finalize`) and bounded multi-core local parallelism (`merge` /
   `assemble`), verifying 100% equivalence to single-machine execution.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.machinery
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'lib'))

import caller_steps as cs
import family_flow as flow
from lib.hgt_direction import EXTRA_COLUMNS

INFER_LOADER = importlib.machinery.SourceFileLoader('inferHGT_dev199_mod', str(ROOT / 'blocks/inferHGT'))
INFER_SPEC = importlib.util.spec_from_loader(INFER_LOADER.name, INFER_LOADER)
INFER = importlib.util.module_from_spec(INFER_SPEC)
INFER_LOADER.exec_module(INFER)

FLANK_LOADER = importlib.machinery.SourceFileLoader('flank_blast_dev199_mod', str(ROOT / 'lib/flanking_blast'))
FLANK_SPEC = importlib.util.spec_from_loader(FLANK_LOADER.name, FLANK_LOADER)
FLANK_BLAST = importlib.util.module_from_spec(FLANK_SPEC)
FLANK_LOADER.exec_module(FLANK_BLAST)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _write_dmp(path: Path, rows) -> None:
    with path.open('w') as fh:
        for row in rows:
            fh.write('\t|\t'.join(str(x) for x in row) + '\t|\n')


def _read_tsv_with_header(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    lines = [ln for ln in path.read_text().splitlines() if ln.strip()]
    assert lines, f'Empty table: {path}'
    reader = csv.DictReader(io.StringIO('\n'.join(lines) + '\n'), delimiter='\t')
    return list(reader.fieldnames or []), list(reader)


class MultigenomesPerSpeciesParallelStep2Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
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
        if cls._build_dir is not None:
            cls._build_dir.cleanup()

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.base = Path(self._tmp.name)
        self.db = self.base / 'db'
        self._build_minimal_db(self.db)

    def tearDown(self):
        self._tmp.cleanup()

    def _build_minimal_db(self, db: Path) -> None:
        td = db / 'routinedatabase/taxdump'
        td.mkdir(parents=True)
        nodes = [
            (1, 1, 'no rank'),
            (2, 1, 'superkingdom'),          # Bacteria
            (1224, 2, 'phylum'),             # Pseudomonadota
            (1236, 1224, 'class'),           # Gammaproteobacteria
            (543, 1236, 'family'),           # Enterobacteriaceae
            (561, 543, 'genus'),             # Escherichia
            (562, 561, 'species'),           # Escherichia coli
            (570, 543, 'genus'),             # Klebsiella
            (573, 570, 'species'),           # Klebsiella pneumoniae
            (2759, 1, 'superkingdom'),       # Eukaryota
            (33090, 2759, 'kingdom'),        # Viridiplantae
            (3041, 33090, 'phylum'),         # Chlorophyta
            (3166, 3041, 'class'),           # Chlorophyceae
            (3052, 3166, 'genus'),           # Chlamydomonas
            (3055, 3052, 'species'),         # Chlamydomonas reinhardtii (SpeciesAlpha)
            (3066, 3166, 'genus'),           # Volvox
            (3067, 3066, 'species'),         # Volvox carteri (SpeciesBeta - 0 HGT)
            (3071, 3166, 'genus'),           # Dunaliella
            (3072, 3071, 'species'),         # Dunaliella salina (SpeciesGamma)
            (751, 3166, 'genus'),            # Gonium
            (33097, 751, 'species'),         # Gonium pectorale (in-group relative)
            (2157, 1, 'superkingdom'),       # Archaea (outgroup)
            (28890, 2157, 'phylum'),         # Euryarchaeota
            (183963, 28890, 'genus'),        # OutGenus
            (401, 183963, 'species'),        # OutSpecies
        ]
        names = [
            (1, 'root', '', 'scientific name'),
            (2, 'Bacteria', '', 'scientific name'),
            (1224, 'Pseudomonadota', '', 'scientific name'),
            (1236, 'Gammaproteobacteria', '', 'scientific name'),
            (543, 'Enterobacteriaceae', '', 'scientific name'),
            (561, 'Escherichia', '', 'scientific name'),
            (562, 'Escherichia coli', '', 'scientific name'),
            (570, 'Klebsiella', '', 'scientific name'),
            (573, 'Klebsiella pneumoniae', '', 'scientific name'),
            (2759, 'Eukaryota', '', 'scientific name'),
            (33090, 'Viridiplantae', '', 'scientific name'),
            (3041, 'Chlorophyta', '', 'scientific name'),
            (3166, 'Chlorophyceae', '', 'scientific name'),
            (3052, 'Chlamydomonas', '', 'scientific name'),
            (3055, 'Chlamydomonas reinhardtii', '', 'scientific name'),
            (3066, 'Volvox', '', 'scientific name'),
            (3067, 'Volvox carteri', '', 'scientific name'),
            (3071, 'Dunaliella', '', 'scientific name'),
            (3072, 'Dunaliella salina', '', 'scientific name'),
            (751, 'Gonium', '', 'scientific name'),
            (33097, 'Gonium pectorale', '', 'scientific name'),
            (2157, 'Archaea', '', 'scientific name'),
            (28890, 'Euryarchaeota', '', 'scientific name'),
            (183963, 'OutGenus', '', 'scientific name'),
            (401, 'OutSpecies', '', 'scientific name'),
        ]
        _write_dmp(td / 'nodes.dmp', nodes)
        _write_dmp(td / 'names.dmp', names)
        _write_dmp(td / 'merged.dmp', [])
        (db / 'routinedatabase/TimeLine.txt').write_text(
            'superkingdom\tBacteria\t2\t3500\n'
            'kingdom\tViridiplantae\t33090\t1200\n'
            'phylum\tChlorophyta\t3041\t900\n'
        )

        # Real EX global family catalog (maps EX hit n_20261031001000000001@@562 -> EXF30_20261126_000000007)
        bucket = 'Bacteria--Pseudomonadota'
        ex_sub = db / 'exclude/subdb'
        ex_sub.mkdir(parents=True, exist_ok=True)
        listing = ex_sub / 'subdb_list.txt'
        listing.write_text(f'{bucket}\t2\n')
        faa = ex_sub / f'sub_{bucket}.faa'
        faa.write_text(
            '>n_20261031001000000000@@562\n' + 'MKTW' * 15 + '\n'
            '>n_20261031001000000001@@562\n' + 'MKTW' * 15 + '\n'
        )
        dmnd = ex_sub / f'sub_{bucket}.faa.dmnd'
        dmnd.write_bytes(b'DMND')

        src_manifest = {'schema': 1, 'buckets': [{'bucket': bucket, 'sequences': 2}]}
        src_bytes = (json.dumps(src_manifest, sort_keys=True) + '\n').encode()
        (db / 'ex_dataset_manifest.json').write_bytes(src_bytes)
        src_sha = _sha256_bytes(src_bytes)

        fam_root = db / 'ex_global_families_root'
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
        (db / 'ex_global_family_registry.json').write_text(json.dumps(reg, indent=2) + '\n')
        (db / 'READY').write_text('ok\n')

    def _build_3species_multigenomes_workdir(self, label: str, all_zero_hgt: bool = False):
        """Construct a complete post-Step-1 3-species `multigenomes` workdir ready for Step 2:
        - SpeciesAlpha (taxid 3055): 2 HGT genes (alpha_hgt1 in HOG:A1, alpha_hgt2 with HOG=NA -> EXF30_20261126_000000007)
        - SpeciesBeta  (taxid 3067): 0 HGT genes (beta_native1 is pure ingroup Chlorophyta, 0 HGT!)
        - SpeciesGamma (taxid 3072): 1 HGT gene (gamma_hgt1 in HOG:G1, whose flanks lack Step 1 merged hits
                                     and are resolved via per-species flanking_blast!)
        """
        env_dir = self.base / f'inputs_{label}'
        env_dir.mkdir(parents=True)
        wroot = self.base / f'work_{label}'
        state = wroot / '.hgtstart6'
        prep = state / 'prepared'
        (prep / 'filesdir').mkdir(parents=True)
        (prep / 'groups').mkdir(parents=True)
        (prep / 'coregene').mkdir(parents=True)

        seq60 = 'MKTW' * 15
        species_defs = [
            ('SpeciesAlpha', '3055', 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii'),
            ('SpeciesBeta', '3067', 'Viridiplantae--Chlorophyta--Volvox_carteri'),
            ('SpeciesGamma', '3072', 'Viridiplantae--Chlorophyta--Dunaliella_salina'),
        ]
        faas, fnas, gffs, tids = [], [], [], []
        for sp_name, tid, _ in species_defs:
            faa = env_dir / f'{sp_name}.faa'
            fna = env_dir / f'{sp_name}.fna'
            gff = env_dir / f'{sp_name}.gff3'
            if sp_name == 'SpeciesAlpha':
                genes = ['alpha_up1', 'alpha_hgt1', 'alpha_mid1', 'alpha_hgt2', 'alpha_dn1', 'alpha_core1']
            elif sp_name == 'SpeciesBeta':
                genes = ['beta_up1', 'beta_native1', 'beta_dn1', 'beta_core1']
            else:
                genes = ['gamma_up1', 'gamma_hgt1', 'gamma_dn1', 'gamma_core1']
            faa.write_text(''.join(f'>{g}\n{seq60}\n' for g in genes))
            fna.write_text(f'>chr_{sp_name}\n' + ('ATG' * 400) + '\n')
            gff_lines = []
            for pos, g in enumerate(genes, 1):
                s = pos * 200
                e = s + 120
                gff_lines.append(f'chr_{sp_name}\tsrc\tgene\t{s}\t{e}\t.\t+\t.\tID=gene_{g}')
                gff_lines.append(f'chr_{sp_name}\tsrc\tmRNA\t{s}\t{e}\t.\t+\t.\tID=tx_{g};Parent=gene_{g}')
                gff_lines.append(f'chr_{sp_name}\tsrc\tCDS\t{s}\t{e}\t.\t+\t0\tID=cds_{g};Parent=tx_{g};protein_id={g}')
            gff.write_text('\n'.join(gff_lines) + '\n')
            sp_prep_dir = prep / f'{sp_name}_dir'
            sp_prep_dir.mkdir(parents=True, exist_ok=True)
            (sp_prep_dir / 'COREids.txt').write_text(f'{genes[-1]}\n')
            faas.append(str(faa))
            fnas.append(str(fna))
            gffs.append(str(gff))
            tids.append(tid)

        # Target & host genes in Step 0 Query_sequences_id.txt
        # Note: gamma_up1 and gamma_dn1 are deliberately NOT given _2refseq_merged in Step 1 so
        # on-demand flanking_blast is exercised for SpeciesGamma!
        qid_rows = [
            ['n__0@@3055', 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.alpha_hgt1@@3055', 'alpha_hgt1', faas[0], 'alpha_hgt1', 'MULTIGENOMES', 'HOG:A1', 'n__0@@3055', 'Y', 'TARGET'],
            ['n__1@@3055', 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.alpha_hgt2@@3055', 'alpha_hgt2', faas[0], 'alpha_hgt2', 'MULTIGENOMES', 'NA', 'n__1@@3055', 'Y', 'TARGET'],
            ['n__2@@3055', 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.alpha_up1@@3055', 'alpha_up1', faas[0], 'alpha_up1', 'MULTIGENOMES', 'HOG:F1', 'n__2@@3055', 'Y', 'TARGET'],
            ['n__3@@3055', 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.alpha_mid1@@3055', 'alpha_mid1', faas[0], 'alpha_mid1', 'MULTIGENOMES', 'HOG:F2', 'n__3@@3055', 'Y', 'TARGET'],
            ['n__4@@3055', 'Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii.alpha_dn1@@3055', 'alpha_dn1', faas[0], 'alpha_dn1', 'MULTIGENOMES', 'HOG:F3', 'n__4@@3055', 'Y', 'TARGET'],
            ['n__5@@3067', 'Viridiplantae--Chlorophyta--Volvox_carteri.beta_native1@@3067', 'beta_native1', faas[1], 'beta_native1', 'MULTIGENOMES', 'HOG:B1', 'n__5@@3067', 'Y', 'TARGET'],
            ['n__6@@3067', 'Viridiplantae--Chlorophyta--Volvox_carteri.beta_up1@@3067', 'beta_up1', faas[1], 'beta_up1', 'MULTIGENOMES', 'HOG:BF1', 'n__6@@3067', 'Y', 'TARGET'],
            ['n__7@@3067', 'Viridiplantae--Chlorophyta--Volvox_carteri.beta_dn1@@3067', 'beta_dn1', faas[1], 'beta_dn1', 'MULTIGENOMES', 'HOG:BF2', 'n__7@@3067', 'Y', 'TARGET'],
            ['n__8@@3072', 'Viridiplantae--Chlorophyta--Dunaliella_salina.gamma_hgt1@@3072', 'gamma_hgt1', faas[2], 'gamma_hgt1', 'MULTIGENOMES', 'HOG:G1', 'n__8@@3072', 'Y', 'TARGET'],
        ]
        cs.write_qid(str(prep / 'Query_sequences_id.txt'), qid_rows)
        for r in qid_rows:
            (prep / 'filesdir' / r[0]).write_text(f'>{r[0]} {r[2]}\n{seq60}\n')

        # External reference leaves on trees
        out_leaf = 'Archaea--Euryarchaeota--OutGenus_OutSpecies.out1@@401'
        gonium_in = 'Viridiplantae--Chlorophyta--Gonium_pectorale.gp1@@33097'
        volvox_sis = 'Viridiplantae--Chlorophyta--Volvox_carteri.vc_ref@@3067'
        ecoli_d1 = 'Bacteria--Pseudomonadota--Escherichia_coli.ec1@@562'
        kleb_d2 = 'Bacteria--Pseudomonadota--Klebsiella_pneumoniae.kp1@@573'

        og_file = env_dir / 'outgroup.txt'
        og_file.write_text(f'{out_leaf}\n')

        bucket = 'Bacteria--Pseudomonadota'
        listing_bytes = (self.db / 'exclude/subdb/subdb_list.txt').read_bytes()
        src_sha = _sha256_bytes((self.db / 'ex_dataset_manifest.json').read_bytes())
        dmnd = self.db / f'exclude/subdb/sub_{bucket}.faa.dmnd'
        dmnd_st = dmnd.stat()

        families = [[r[6] if r[6] != 'NA' else f'__nohog__:{r[0]}', [r[0]]] for r in qid_rows]
        hgt_nids = set() if all_zero_hgt else {'n__0@@3055', 'n__1@@3055', 'n__8@@3072'}

        for fam_idx, r in enumerate(qid_rows):
            nid, longid, shortid = r[0], r[1], r[2]
            fdir = state / 'families' / str(fam_idx)
            (fdir / 'filesdir').mkdir(parents=True)
            (fdir / 'treedir').mkdir(parents=True)
            (fdir / 'groups').mkdir(parents=True)
            cs.write_qid(str(fdir / 'Query_sequences_id.txt'), [r])
            (fdir / 'filesdir' / nid).write_text(f'>{nid} {shortid}\n{seq60}\n')
            (fdir / 'groups/groups.tsv').write_text(f'0\t{nid}\t{nid}\t{fam_idx}\n')

            # EX global family receipt inside family checkpoint
            token = 'Q00000000'
            local_qid_bytes = (fdir / 'Query_sequences_id.txt').read_bytes()
            base_receipt = {
                'query_annotations_sha256': _sha256_bytes(local_qid_bytes),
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
                    'gid': 0, 'token': token, 'rep': nid, 'members': [nid],
                    'src_hog_gid': fam_idx, 'header': '>' + nid,
                    'sequence_sha256': _sha256_bytes(seq60.encode()),
                }],
            )
            (fdir / '.step2_inputs.json').write_text(json.dumps(inp))
            cdir = fdir / '.exdb_step2' / fp
            bdir = cdir / 'batch00000'
            res_dir = bdir / '.bucket_results' / bucket / 'hits'
            res_dir.mkdir(parents=True, exist_ok=True)
            (cdir / 'plan.json').write_text(json.dumps({'fingerprint': fp, 'query_count': 1, 'batch_size': 64}))
            (bdir / 'queries.faa').write_text(f'>{token}\n{seq60}\n')
            hit_bytes = (
                f'{token}\t60\tn_20261031001000000001@@562\t60\t88.0\t60\t1e-28\t120.0\n'.encode()
                if nid in hgt_nids else b''
            )
            (res_dir / f'{token}.tsv').write_bytes(hit_bytes)
            (bdir / '.bucket_results' / bucket / 'complete.json').write_text(json.dumps({
                'schema': 2,
                'query_sizes': {token: len(hit_bytes)},
                'query_sha256': {token: _sha256_bytes(hit_bytes)},
            }))

            outputs = []
            rel_m = f'filesdir/{nid}_2refseq_merged'
            rel_phy = f'filesdir/{nid}.phy.txt'
            if nid in hgt_nids:
                (fdir / rel_m).write_text(
                    f'Query= {nid}\n'
                    '>n__562@@562\n Score = 150 bits (100),  Expect = 1e-70,\n'
                    '>n__573@@573\n Score = 135 bits (100),  Expect = 1e-60,\n'
                    '>n__3067@@3067\n Score = 95 bits (100),  Expect = 1e-35,\n'
                    '>n__33097@@33097\n Score = 45 bits (100),  Expect = 1e-10,\n'
                )
                rel_t = f'treedir/{longid}.treefile'
                (fdir / rel_t).write_text(
                    f'({out_leaf}:1.0,({gonium_in}:0.8,'
                    f'({kleb_d2}:0.2,({ecoli_d1}:0.15,({longid}:0.1,{volvox_sis}:0.1)96:0.25)96:0.25)95:0.35)95:0.4);\n'
                )
                (fdir / rel_phy).write_text(f'6 60\n{nid.replace("@@", "--")} {seq60}\n')
                outputs.extend([rel_m, rel_t, rel_phy])
            else:
                # Host/native gene: strong Eukaryota ingroup hit -> code 2 host flank & 0 HGT
                (fdir / rel_m).write_text(
                    f'Query= {nid}\n'
                    '>n__33097@@33097\n Score = 180 bits (100),  Expect = 1e-80,\n'
                )
                rel_t = f'treedir/{longid}.treefile'
                (fdir / rel_t).write_text(
                    f'({out_leaf}:1.0,({gonium_in}:0.2,({volvox_sis}:0.15,{longid}:0.1)95:0.2)95:0.4);\n'
                )
                outputs.extend([rel_m, rel_t])

            (fdir / 'Database_sequences_id.txt').write_text(
                f'n__562@@562\t{ecoli_d1}\n'
                f'n__573@@573\t{kleb_d2}\n'
                f'n__3067@@3067\t{volvox_sis}\n'
                f'n__33097@@33097\t{gonium_in}\n'
                f'n__401@@401\t{out_leaf}\n'
            )
            (fdir / 'outputs.json').write_text(json.dumps({'outputs': outputs, 'subgroups': 1}))

        flow.atomic(flow.receipt(wroot, 0), 'DONE\n')
        flow.atomic(flow.receipt(wroot, 1, 1), 'DONE\n')
        flow.atomic(flow.receipt(wroot, 1, 2), 'DONE\n')

        def make_args(step='2', case=2, case_id=0, step2_part=None, th=4, pj=1):
            ns = SimpleNamespace(
                mode='multigenomes', mode_tag='multigenomes',
                workdir=str(wroot), db=str(self.db),
                fl=','.join(faas), id=','.join(tids),
                gnm=','.join(fnas), gff3=','.join(gffs), gtf=None, gff=None,
                fls=list(faas), ids=list(tids), gnms=list(fnas), gffs=list(gffs), gff_flag='gff3',
                hid_species={},
                qid_file=str(wroot / 'Query_sequences_id.txt'),
                groups_tsv=str(wroot / 'groups/groups.tsv'),
                target=None, target_resolved='', singleseq_mode=False, nofilter=False,
                donor='Bacteria', optional='Viridiplantae', cutoff=70.0, ignore='Out',
                root_method='outgroup', root_outgroup=str(og_file), root_window=0.05,
                gtdb_tip_taxa=None, timetree_dir=None,
                direction_outgroup_assist=False, direction_local_dtl=False,
                ssnode=1, asnode=1, outgroupsize=1, minimalReceptorNumber=0, minimalDonorNumber=0,
                minAI=20.0, minHU=40.0, minHBL=0.1, minCH=80.0, taxonresolution=3, flank_n=1,
                fat=False, th=th, pj=pj, sst='diamond', clust='hog',
                tt=None, py=100, cs=50, sf=10, timehgt=False, force=False,
                savestoragespace=False, finalize=False, resume=False, quiet=False,
                max_active_cases=None, node_scratch=False,
                case=case, case_id=case_id, step=step,
            )
            if step2_part is not None:
                ns.step2_part = step2_part
            return ns

        cases_alloc = [[0, 1, 2, 3, 4], [5, 6, 7, 8]]
        manifest_data = {
            'schema': 6, 'representative_scans': True, 'representative_round1': True,
            'config': flow.config(make_args(), 'multigenomes'),
            'families': families, 'cases': cases_alloc,
            'requested': 2, 'case_n': 2, 'max_active_cases': 2, 'node_scratch': False,
        }
        (wroot / 'case_commands').mkdir(parents=True)
        (wroot / 'case_commands/manifest.json').write_text(json.dumps(manifest_data))
        (wroot / 'case_commands/step1.commands.sh').write_text('#!/bin/sh\ncd /tmp && echo 1\ncd /tmp && echo 2\n')
        return wroot, make_args

    def _install_pipeline_mocks(self, real_subprocess_run, flank_calls_out: list, sp_post_calls_out: list):
        """Intercept only external DIAMOND/flanking_blast subprocesses inside inferHGT and
        record per-species step4/step5 post-processing, while letting real nestedin13c,
        real S4a direction, real EX global family catalog, real distribute_results, and
        real step4_collate execute end-to-end!
        """
        def intercept_subprocess_run(cmd, *args, **kwargs):
            cmd_list = [str(x) for x in cmd]
            exe = os.path.basename(cmd_list[0])
            if 'diamond' in exe and 'blastp' in cmd_list:
                out_p = Path(cmd_list[cmd_list.index('-o') + 1])
                out_p.write_text('')
                return subprocess.CompletedProcess(cmd, 0, '', '')
            if len(cmd_list) >= 2 and os.path.basename(cmd_list[1]) == 'flanking_blast':
                wdir = Path(cmd_list[cmd_list.index('-w') + 1])
                fl_p = Path(cmd_list[cmd_list.index('-fl') + 1])
                tid = cmd_list[cmd_list.index('-id') + 1]
                pids = [x for x in cmd_list[cmd_list.index('--protein-ids') + 1].split(',') if x]
                mapping, _ = FLANK_BLAST.index_fasta(str(fl_p), tid, str(wdir))
                for pid in pids:
                    _, nid = FLANK_BLAST.resolve_nid(pid, mapping)
                    (wdir / 'filesdir' / f'{nid}_2refseq_merged').write_text(
                        f'Query= {nid} {pid}\n>n__33097@@33097\n Score = 175 bits (100),  Expect = 1e-75,\n'
                    )
                flank_calls_out.append((fl_p.stem, tid, tuple(pids), str(wdir)))
                return subprocess.CompletedProcess(cmd, 0, '', '')
            if (exe == 'inferHGT' or (exe == os.path.basename(sys.executable) and any('inferHGT' in c for c in cmd_list))) and '--case-id' not in cmd_list and '-dir' not in cmd_list:
                # Run global/flank inferHGT passes in-process so flanking_blast / diamond mocks apply cleanly!
                inf_idx = 0 if exe == 'inferHGT' else next(i for i, c in enumerate(cmd_list) if c.endswith('inferHGT'))
                saved_argv = sys.argv
                try:
                    sys.argv = cmd_list[inf_idx:]
                    INFER.main()
                finally:
                    sys.argv = saved_argv
                return subprocess.CompletedProcess(cmd, 0, '', '')
            return real_subprocess_run(cmd, *args, **kwargs)

        def record_sp_step(stage_name):
            def _fn(sp_args):
                sp_dir = Path(sp_args.workdir)
                info_p = sp_dir / 'HGT_final_info.txt'
                assert info_p.is_file(), f'{stage_name} expected {info_p} to exist already!'
                hdr, rows = _read_tsv_with_header(info_p)
                marker_p = sp_dir / f'.mock_{stage_name}.json'
                marker_p.write_text(json.dumps({
                    'stage': stage_name, 'cols': len(hdr), 'rows': len(rows),
                    'shortnames': [r['Shortname'] for r in rows],
                }))
                sp_post_calls_out.append((sp_dir.name, stage_name, len(rows)))
            return _fn

        return intercept_subprocess_run, record_sp_step

    def test_1_multigenomes_3species_distributed_species_parallel_vs_single_node_equivalence(self):
        """End-to-end 3-species `multigenomes` (SpeciesAlpha=2 HGTs, SpeciesBeta=0 HGTs,
        SpeciesGamma=1 HGT with on-demand flank search + real EX global family DB):
        distributed species-parallel (`prepare -> 1..2 -> flank:1..3 -> annotate -> species:1..3 -> finalize`),
        sharded `--step2-part merge`, and single-command `--step 2` produce 100% identical
        per-species `<stem>_dir/HGT_final_info.txt` tables and global outputs!
        """
        real_run = subprocess.run
        env_patch = dict(os.environ)
        env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')

        results_by_mode = {}
        for exec_mode in ('distributed_species', 'sharded_merge', 'single_step2'):
            wroot, make_args = self._build_3species_multigenomes_workdir(exec_mode)
            flank_calls, post_calls = [], []
            intercept_run, record_sp = self._install_pipeline_mocks(real_run, flank_calls, post_calls)

            with patch.dict(os.environ, env_patch), \
                 patch.object(subprocess, 'run', side_effect=intercept_run), \
                 patch.object(cs, 'step4_codonusage', side_effect=record_sp('codonusage')), \
                 patch.object(cs, 'step4_compare', side_effect=record_sp('compare')), \
                 patch.object(cs, 'step4_intron', side_effect=record_sp('intron')), \
                 patch.object(cs, 'step5_visualization', side_effect=record_sp('visualization')):
                if exec_mode == 'distributed_species':
                    flow.run(make_args(step='2', case=2, step2_part='prepare'), 'multigenomes', lambda _: None)
                    for cid in (1, 2):
                        flow.run(make_args(step='2', case=2, case_id=cid), 'multigenomes', lambda _: None)
                    for sp_i in (1, 2, 3):
                        flow.run(make_args(step='2', case=2, case_id=0, step2_part=f'flank:{sp_i}'), 'multigenomes', lambda _: None)
                    # When `annotate` runs now, SpeciesGamma's flanks were ALREADY pre-resolved in `.flank_species/*`,
                    # so `annotate` must trigger ZERO additional flanking_blast calls!
                    flank_count_after_prewarm = len(flank_calls)
                    self.assertEqual(flank_count_after_prewarm, 1)
                    self.assertEqual(flank_calls[0][0], 'SpeciesGamma')
                    flow.run(make_args(step='2', case=2, case_id=0, step2_part='annotate'), 'multigenomes', lambda _: None)
                    self.assertEqual(len(flank_calls), flank_count_after_prewarm,
                                     'annotate must reuse pre-computed .flank_species evidence without re-running flanking_blast!')
                    for sp_i in (1, 2, 3):
                        flow.run(make_args(step='2', case=2, case_id=0, step2_part=f'species:{sp_i}'), 'multigenomes', lambda _: None)
                    flow.run(make_args(step='2', case=2, case_id=0, step2_part='finalize'), 'multigenomes', lambda _: None)
                elif exec_mode == 'sharded_merge':
                    flow.run(make_args(step='2', case=2, step2_part='prepare'), 'multigenomes', lambda _: None)
                    for cid in (1, 2):
                        flow.run(make_args(step='2', case=2, case_id=cid), 'multigenomes', lambda _: None)
                    flow.run(make_args(step='2', case=2, case_id=0, step2_part='merge', th=8), 'multigenomes', lambda _: None)
                else:
                    flow.run(make_args(step='2', case=0, case_id=0, step2_part=None, th=8), 'multigenomes', lambda _: None)

            self.assertTrue(flow.done(flow.receipt(wroot, 2)))
            res_dir = wroot / 'results'
            self.assertTrue(res_dir.is_symlink())
            g_hdr, g_rows = _read_tsv_with_header(res_dir / 'HGT_final_info.txt')
            # Verify S4a direction columns AND EX global family columns AND metadata columns are present!
            for required_col in ('#GeneName', 'Shortname', 'Role', 'DirectionScore', 'DirectionPreference',
                                 'DonorNode', 'ReceptorNode', 'OGFamily', 'Description',
                                 'FamilySource', 'EXFamilyStatus', 'EXEvidence', 'KO', 'KOStatus',
                                 'DirectionStatus', 'DirectionEvidence', 'RootedTree'):
                self.assertIn(required_col, g_hdr, f'Missing {required_col} in {exec_mode} global header')
            self.assertEqual(len(g_rows), 3, f'Expected 3 retained HGT genes globally in {exec_mode}, got {g_rows}')

            per_sp_snapshot = {}
            expected_counts = {'SpeciesAlpha': 2, 'SpeciesBeta': 0, 'SpeciesGamma': 1}
            for sp_stem, exp_n in expected_counts.items():
                sp_res_dir = res_dir / f'{sp_stem}_dir'
                sp_top_link = wroot / f'{sp_stem}_dir'
                self.assertTrue(sp_res_dir.is_dir(), f'Missing {sp_res_dir}')
                self.assertTrue(sp_top_link.is_symlink(), f'Missing top-level convenience symlink {sp_top_link}')
                self.assertEqual(sp_top_link.resolve(), sp_res_dir.resolve())

                sp_info = sp_res_dir / 'HGT_final_info.txt'
                self.assertTrue(sp_info.is_file(), f'Missing per-species HGT_final_info.txt for {sp_stem}')
                sp_hdr, sp_rows = _read_tsv_with_header(sp_info)
                # EXACT header & column count equality with global HGT_final_info.txt!
                self.assertEqual(sp_hdr, g_hdr, f'{sp_stem} header differs from global HGT_final_info.txt')
                self.assertEqual(len(sp_hdr), len(g_hdr))
                self.assertEqual(len(sp_rows), exp_n, f'Unexpected row count for {sp_stem}: {sp_rows}')

                # Every retained gene's relative HGT_direction/* and ex_families/* evidence files must exist inside <stem>_dir!
                for row in sp_rows:
                    self.assertEqual(row['Role'], 'asReceptor')
                    for must_col in ('DirectionEvidence', 'RootedTree'):
                        rel_p = row[must_col]
                        self.assertTrue(rel_p.startswith('HGT_direction/'), f'{must_col}={rel_p}')
                        self.assertTrue((sp_res_dir / rel_p).is_file(), f'Missing {sp_res_dir / rel_p}')
                    for opt_col in ('ReferenceTree', 'GeneTreeSimplified', 'RootAlternatives'):
                        rel_p = row.get(opt_col, 'NA')
                        if rel_p not in ('', 'NA'):
                            self.assertTrue((sp_res_dir / rel_p).is_file(), f'Missing {sp_res_dir / rel_p}')
                    self.assertTrue((sp_res_dir / 'ex_families').is_dir())
                    ex_subdirs = list((sp_res_dir / 'ex_families').glob('*/evidence.json'))
                    self.assertEqual(len(ex_subdirs), 1)

                # Verify SpeciesAlpha's HOG + EXF assignments!
                if sp_stem == 'SpeciesAlpha':
                    by_short = {r['Shortname']: r for r in sp_rows}
                    self.assertEqual(by_short['alpha_hgt1']['OGFamily'], 'HOG:A1')
                    self.assertEqual(by_short['alpha_hgt1']['FamilySource'], 'HOG')
                    self.assertEqual(by_short['alpha_hgt2']['OGFamily'], 'EXF30_20261126_000000007')
                    self.assertEqual(by_short['alpha_hgt2']['FamilySource'], 'EXF')
                    self.assertEqual(by_short['alpha_hgt2']['EXFamilyStatus'], 'assigned')

                # Verify all 4 per-species postprocess stages ran on <stem>_dir!
                for stg in ('codonusage', 'compare', 'intron', 'visualization'):
                    self.assertTrue((sp_res_dir / f'.mock_{stg}.json').is_file(), f'{sp_stem} missing {stg}')

                # Normalize volatile EX folder hash out of snapshot if needed — wait: EXEvidence in table is 'direct_query'!
                per_sp_snapshot[sp_stem] = {
                    'header': sp_hdr,
                    'rows': [{k: v for k, v in r.items()} for r in sp_rows],
                    'hgt_ids': (sp_res_dir / 'HGTids.txt').read_text(),
                    'events': (sp_res_dir / 'HGT_events.txt').read_text(),
                    'flanking': (sp_res_dir / 'HGT_filtered__flanking_info').read_text(),
                }
            results_by_mode[exec_mode] = {
                'global_header': g_hdr,
                'global_rows': g_rows,
                'species': per_sp_snapshot,
            }

        # Assert 100% equivalence across distributed_species, sharded_merge, and single_step2!
        self.assertEqual(results_by_mode['distributed_species'], results_by_mode['sharded_merge'])
        self.assertEqual(results_by_mode['distributed_species'], results_by_mode['single_step2'])

        # Retrieve reference header for test_2 comparison
        self._reference_header = results_by_mode['distributed_species']['global_header']

    def test_2_zero_hgt_across_all_species_preserves_full_ex_and_direction_headers_everywhere(self):
        """Even when 0 HGT genes survive across ALL 3 species, global `HGT_final_info.txt` and
        all 3 `<stem>_dir/HGT_final_info.txt` files exist with the exact same canonical header
        and column order (including `DirectionScore` right after `Role`, `OGFamily`, `Description`, `KO`).
        """
        real_run = subprocess.run
        env_patch = dict(os.environ)
        env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')

        wroot_pos, make_args_pos = self._build_3species_multigenomes_workdir('pos_ref', all_zero_hgt=False)
        wroot_zero, make_args_zero = self._build_3species_multigenomes_workdir('all_zero', all_zero_hgt=True)

        for wroot, make_args in ((wroot_pos, make_args_pos), (wroot_zero, make_args_zero)):
            fc, pc = [], []
            intercept_run, record_sp = self._install_pipeline_mocks(real_run, fc, pc)
            with patch.dict(os.environ, env_patch), \
                 patch.object(subprocess, 'run', side_effect=intercept_run), \
                 patch.object(cs, 'step4_codonusage', side_effect=record_sp('codonusage')), \
                 patch.object(cs, 'step4_compare', side_effect=record_sp('compare')), \
                 patch.object(cs, 'step4_intron', side_effect=record_sp('intron')), \
                 patch.object(cs, 'step5_visualization', side_effect=record_sp('visualization')):
                flow.run(make_args(step='2', case=2, step2_part='prepare'), 'multigenomes', lambda _: None)
                for cid in (1, 2):
                    flow.run(make_args(step='2', case=2, case_id=cid), 'multigenomes', lambda _: None)
                flow.run(make_args(step='2', case=2, step2_part='annotate'), 'multigenomes', lambda _: None)
                for sp_i in (1, 2, 3):
                    flow.run(make_args(step='2', case=2, step2_part=f'species:{sp_i}'), 'multigenomes', lambda _: None)
                flow.run(make_args(step='2', case=2, step2_part='finalize'), 'multigenomes', lambda _: None)

        pos_hdr, pos_rows = _read_tsv_with_header(wroot_pos / 'results/HGT_final_info.txt')
        zero_hdr, zero_rows = _read_tsv_with_header(wroot_zero / 'results/HGT_final_info.txt')
        self.assertEqual(len(pos_rows), 3)
        self.assertEqual(len(zero_rows), 0)
        self.assertEqual(zero_hdr, pos_hdr, '0-HGT global header must match N-HGT global header column-for-column!')

        for sp_stem in ('SpeciesAlpha', 'SpeciesBeta', 'SpeciesGamma'):
            sp_info = wroot_zero / 'results' / f'{sp_stem}_dir' / 'HGT_final_info.txt'
            self.assertTrue(sp_info.is_file())
            sp_hdr, sp_rows = _read_tsv_with_header(sp_info)
            self.assertEqual(sp_hdr, pos_hdr)
            self.assertEqual(sp_rows, [])

    def test_3_cross_species_identical_shortname_disambiguated_by_genename_and_nid(self):
        """When two species share an identical short protein ID (e.g. `evm.model.1`),
        `distribute_results`, `dedup_hgt_events`, and `_step4_collate_unlocked` route
        HGT rows, IDs, trees, and alignments strictly by `#GeneName` / `nid` provenance.
        """
        work = self.base / 'dup_short_work'
        (work / 'filesdir').mkdir(parents=True)
        (work / 'treedir').mkdir(parents=True)
        sp1_faa = self.base / 'SpOne.faa'
        sp2_faa = self.base / 'SpTwo.faa'
        sp1_faa.write_text('>evm.model.1\nMKTW\n')
        sp2_faa.write_text('>evm.model.1\nMKTW\n')

        qid_rows = [
            ['n__0@@3055', 'Viridiplantae--Chlorophyta--SpOne.evm.model.1@@3055', 'evm.model.1', str(sp1_faa), 'evm.model.1', 'MULTIGENOMES', 'HOG:X1', 'n__0@@3055', 'Y', 'TARGET'],
            ['n__1@@3067', 'Viridiplantae--Chlorophyta--SpTwo.evm.model.1@@3067', 'evm.model.1', str(sp2_faa), 'evm.model.1', 'MULTIGENOMES', 'HOG:X1', 'n__1@@3067', 'Y', 'TARGET'],
        ]
        cs.write_qid(str(work / 'Query_sequences_id.txt'), qid_rows)
        (work / 'Database_sequences_id.txt').write_text('')

        # Only SpOne's evm.model.1 is an HGT!
        (work / 'HGT_final_info.txt').write_text(
            '#GeneName\tShortname\tRole\tDonorNode\tOGFamily\n'
            'Viridiplantae--Chlorophyta--SpOne.evm.model.1@@3055\tevm.model.1\tasReceptor\tBacteria\tHOG:X1\n'
        )
        (work / 'HGTids.txt').write_text('evm.model.1\n')
        (work / 'filesdir/n__0@@3055.phy.txt').write_text('1 4\nn__0--3055 MKTW\n')
        (work / 'treedir/Viridiplantae--Chlorophyta--SpOne.evm.model.1@@3055.treefile').write_text('(a:1,b:1);\n')

        args = SimpleNamespace(
            workdir=str(work),
            qid_file=str(work / 'Query_sequences_id.txt'),
            fls=[str(sp1_faa), str(sp2_faa)],
            # Deliberately simulate legacy overwritten hid_species={'evm.model.1': 'SpTwo'}!
            hid_species={'evm.model.1': 'SpTwo'},
            mode_tag='multigenomes',
            savestoragespace=False,
            finalize=False,
        )
        cs.dedup_hgt_events(args)
        cs.distribute_results(args)
        cs.step4_collate(args)

        h1, r1 = _read_tsv_with_header(work / 'SpOne_dir/HGT_final_info.txt')
        h2, r2 = _read_tsv_with_header(work / 'SpTwo_dir/HGT_final_info.txt')
        self.assertEqual(h1, h2)
        self.assertEqual(len(r1), 1)
        self.assertEqual(r1[0]['#GeneName'], 'Viridiplantae--Chlorophyta--SpOne.evm.model.1@@3055')
        self.assertEqual(len(r2), 0, 'SpTwo must NOT falsely inherit SpOne HGT with colliding Shortname!')
        self.assertEqual((work / 'SpOne_dir/HGTids.txt').read_text(), 'evm.model.1\n')
        self.assertEqual((work / 'SpTwo_dir/HGTids.txt').read_text(), '')
        self.assertEqual((work / 'SpOne_dir/HGT_events.txt').read_text(), 'evm.model.1\n')
        self.assertEqual((work / 'SpTwo_dir/HGT_events.txt').read_text(), '')
        self.assertTrue((work / 'SpOne_dir/alignmentdir/evm.model.1.fas').is_file())
        self.assertFalse((work / 'SpTwo_dir/alignmentdir/evm.model.1.fas').exists())
        self.assertTrue((work / 'SpOne_dir/treedir/Viridiplantae--Chlorophyta--SpOne.evm.model.1@@3055.treefile').is_file())

    def test_4_case_commands_generation_check_step_and_missing_species_recovery(self):
        """`--step2-part prepare` emits `step2.{shards,flank,annotate,species,finalize,merge}.sh`;
        `--check-step 2` tracks species progress; `--step2-part finalize` blocks on incomplete
        species workers and writes `.progress/step2/missing_species_commands.sh`.
        """
        real_run = subprocess.run
        env_patch = dict(os.environ)
        env_patch['PATH'] = str(self.binary.parent) + os.pathsep + env_patch.get('PATH', '')
        wroot, make_args = self._build_3species_multigenomes_workdir('cmd_recovery')
        fc, pc = [], []
        intercept_run, record_sp = self._install_pipeline_mocks(real_run, fc, pc)

        with patch.dict(os.environ, env_patch), \
             patch.object(subprocess, 'run', side_effect=intercept_run), \
             patch.object(cs, 'step4_codonusage', side_effect=record_sp('codonusage')), \
             patch.object(cs, 'step4_compare', side_effect=record_sp('compare')), \
             patch.object(cs, 'step4_intron', side_effect=record_sp('intron')), \
             patch.object(cs, 'step5_visualization', side_effect=record_sp('visualization')):
            flow.run(make_args(step='2', case=2, step2_part='prepare'), 'multigenomes', lambda _: None)
            cc_dir = wroot / 'case_commands'
            for name in ('step2.shards.sh', 'step2.flank.sh', 'step2.annotate.sh',
                         'step2.species.sh', 'step2.finalize.sh', 'step2.merge.sh'):
                self.assertTrue((cc_dir / name).is_file(), f'Missing {name}')
            sp_cmds = [ln for ln in (cc_dir / 'step2.species.sh').read_text().splitlines() if ln.startswith('cd ')]
            fl_cmds = [ln for ln in (cc_dir / 'step2.flank.sh').read_text().splitlines() if ln.startswith('cd ')]
            self.assertEqual(len(sp_cmds), 3)
            self.assertEqual(len(fl_cmds), 3)
            self.assertIn('--step2-part species:2', sp_cmds[1])
            self.assertIn('--step2-part flank:3', fl_cmds[2])

            # Run shards + annotate + species:1 and species:3 (skip species:2)
            for cid in (1, 2):
                flow.run(make_args(step='2', case=2, case_id=cid), 'multigenomes', lambda _: None)
            flow.run(make_args(step='2', case=2, step2_part='annotate'), 'multigenomes', lambda _: None)
            flow.run(make_args(step='2', case=2, step2_part='species:1'), 'multigenomes', lambda _: None)
            flow.run(make_args(step='2', case=2, step2_part='species:3'), 'multigenomes', lambda _: None)

            # check_step must report 2/3 species DONE and missing species:2,finalize
            buf = io.StringIO()
            with patch('sys.stdout', buf):
                rc = flow.check_step(['--check-step', '2', '--workdir', str(wroot)])
            self.assertEqual(rc, 1)
            self.assertIn('species 2/3 DONE', buf.getvalue())
            self.assertIn('species:2,finalize', buf.getvalue())

            # finalize must block and write missing_species_commands.sh for species:2
            with self.assertRaisesRegex(ValueError, 'missing species: 2'):
                flow.run(make_args(step='2', case=2, step2_part='finalize'), 'multigenomes', lambda _: None)
            miss_sh = wroot / '.progress/step2/missing_species_commands.sh'
            self.assertTrue(miss_sh.is_file())
            self.assertIn('--step2-part species:2', miss_sh.read_text())

            # Finish species:2 -> finalize succeeds and cleans up missing_species_commands.sh!
            flow.run(make_args(step='2', case=2, step2_part='species:2'), 'multigenomes', lambda _: None)
            flow.run(make_args(step='2', case=2, step2_part='finalize'), 'multigenomes', lambda _: None)
            self.assertFalse(miss_sh.exists())
            self.assertEqual(flow.check_step(['--check-step', '2', '--workdir', str(wroot)]), 0)

    def test_5_bounded_parallel_species_postprocess_runs_concurrently_under_multicore(self):
        """Under `th=8`, `_run_species_postprocess_batch` executes multiple `<stem>_dir`
        species concurrently rather than serially, splitting the thread budget cleanly.
        """
        root = self.base / 'conc_work'
        state = root / '.hgtstart6'
        dest = state / 'global'
        for sp in ('sp1', 'sp2', 'sp3'):
            (dest / f'{sp}_dir').mkdir(parents=True)
        args = SimpleNamespace(
            workdir=str(dest), th=8, pj=1, force=False,
            fls=['sp1.faa', 'sp2.faa', 'sp3.faa'],
            ids=['1', '2', '3'], gnms=['', '', ''], gffs=[], gff_flag=None,
        )
        active = 0
        peak_active = 0
        seen_threads = []
        lock = threading.Lock()
        barrier = threading.Barrier(2, timeout=5.0)

        def slow_codon(sp_a):
            nonlocal active, peak_active
            with lock:
                active += 1
                peak_active = max(peak_active, active)
                seen_threads.append(sp_a.th)
            try:
                barrier.wait()
            except threading.BrokenBarrierError:
                pass
            time.sleep(0.05)
            with lock:
                active -= 1

        with patch.object(cs, 'step4_codonusage', side_effect=slow_codon), \
             patch.object(cs, 'step4_compare'), \
             patch.object(cs, 'step4_intron'), \
             patch.object(cs, 'step5_visualization'):
            flow._run_species_postprocess_batch(args, root, state, args, multi=True, track_receipts=True)

        self.assertGreaterEqual(peak_active, 2, 'Expected >=2 species postprocess workers to overlap concurrently!')
        self.assertTrue(all(t == 4 for t in seen_threads), f'Expected 8 threads / 2 workers = 4 threads each, got {seen_threads}')
        for k in (1, 2, 3):
            self.assertTrue(flow.done(flow.step2_stage_receipt(root, f'species{k}')))

    def test_6_multiseqs_empty_hid_species_still_writes_all_per_species_hgt_final_info(self):
        """In `multiseqs` (even when `hid_species={}` because targets matched only one species or 0 HGTs),
        `distribute_results` still writes `<stem>_dir/HGT_final_info.txt` for 100% of input species.
        """
        work = self.base / 'mseqs_work'
        work.mkdir(parents=True)
        (work / 'HGT_final_info.txt').write_text('#GeneName\tShortname\tRole\tOGFamily\n')
        args = SimpleNamespace(
            workdir=str(work),
            qid_file=str(work / 'Query_sequences_id.txt'),
            fls=['/tmp/A_sp.faa', '/tmp/B_sp.faa', '/tmp/C_sp.faa'],
            hid_species={},
            mode_tag='multiseqs',
        )
        cs.distribute_results(args)
        for stem in ('A_sp', 'B_sp', 'C_sp'):
            p = work / f'{stem}_dir' / 'HGT_final_info.txt'
            self.assertTrue(p.is_file(), f'Missing {p}')
            hdr, rows = _read_tsv_with_header(p)
            self.assertEqual(hdr, ['#GeneName', 'Shortname', 'Role', 'OGFamily'])
            self.assertEqual(rows, [])


if __name__ == '__main__':
    unittest.main()
