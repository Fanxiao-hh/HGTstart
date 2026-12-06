"""Clean single-species deliverable normalizer, prefix stripper, and packager (dev19.10).

Ensures every `<stem>_dir/` (and single-genome output directory after visualization)
contains ONLY the 9 clean user-facing deliverables:
  1. `HGT_final_info.txt`   (32-column slimmed schema ending at `DonorRepresentative`,
                             synthetic multi-species prefix stripped, `KO` & `ReferenceTree`
                             populated, `[Crown-Stem]` `DNtime` & `RNtime` aligned)
  2. `HGTids.txt`           (prefix-free protein IDs)
  3. `COREids.txt`          (prefix-free, deduplicated against HGT & GFF-verified)
  4. `HGT_report.html`      (self-contained interactive report with real Description & Swiss-Prot)
  5. `reportdir/`           (uncompressed vector figures, source tables, direction evidence JSONs)
  6. `compare/`             (`intron/`, `codonusage/`, `functional_enrichment/`, plus clean TSVs)
  7. `alignmentdir.tar.gz`  (prefix-free `.fas` alignments)
  8. `blastdir.tar.gz`      (prefix-free `.blast.out` / `_2refseq_merged` evidence)
  9. `treedir.tar.gz`       (prefix-free `.treefile` Newick gene trees)
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import tarfile
from typing import Dict, Iterable, List, Optional, Set, Tuple

CLEAN_FINAL_COLUMNS: List[str] = [
    '#GeneName', 'Shortname', 'Role', 'DonorNode', 'DNtime',
    'ReceptorNode', 'RNtime', 'timeHGT', 'MSMH_OUT', 'MSMH_IN',
    'AI(CHE)', 'hU(CHS)', 'hBL(CHBL)', 'NodeLevel', 'OGFamily',
    'EGGNOGTerm', 'PANTHERTerm', 'SuperFamilyTerm', 'InterproscanTerm',
    'GOTerm', 'KEGGTerm', 'PfamTerm', 'KO', 'ParalogRep',
    'DirectionReason', 'QueryNode', 'PartnerNode', 'DonorTaxid',
    'ReceptorTaxid', 'ReferenceTree', 'DirectionEvidence',
    'DonorRepresentative',
]

ALLOWED_ROOT_ITEMS: Set[str] = {
    'HGT_final_info.txt',
    'HGTids.txt',
    'COREids.txt',
    'HGT_report.html',
    'reportdir',
    'compare',
    'alignmentdir.tar.gz',
    'blastdir.tar.gz',
    'treedir.tar.gz',
}

NA_SET = {'', '.', '-', 'NA', 'N/A', 'None', None}


def _safe_write_text(p, content, *args, **kwargs):
    p.unlink(missing_ok=True)
    return p.write_text(content, *args, **kwargs)

def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def detect_species_prefix(workdir: Path, fl_path: Optional[str] = None) -> str:
    """Detect synthetic multi-species prefix (e.g. `A044_` from `A044_Viridiplantae..._dir`)."""
    candidates = []
    if fl_path:
        stem = Path(fl_path).stem
        if '_' in stem:
            candidates.append(stem.split('_', 1)[0] + '_')
    dir_stem = workdir.name.removesuffix('_dir')
    if '_' in dir_stem:
        candidates.append(dir_stem.split('_', 1)[0] + '_')

    fa_samples: List[str] = []
    if fl_path and os.path.isfile(fl_path):
        with open(fl_path) as fh:
            for ln in fh:
                if ln.startswith('>'):
                    fa_samples.append(ln[1:].split()[0])
                    if len(fa_samples) >= 50:
                        break

    sample_ids: List[str] = []
    for fn in ('HGTids.txt', 'COREids.txt'):
        p = workdir / fn
        if p.is_file():
            sample_ids.extend([ln.strip() for ln in p.read_text().splitlines() if ln.strip()][:50])

    for pref in dict.fromkeys(candidates):
        if not re.fullmatch(r'(?:s\d+__|[A-Za-z]+\d+_)', pref):
            continue
        if fa_samples and sum(1 for x in fa_samples if x.startswith(pref)) >= max(1, int(0.8 * len(fa_samples))):
            return pref
        if sample_ids and sum(1 for x in sample_ids if x.startswith(pref)) >= max(1, int(0.8 * len(sample_ids))):
            return pref
        if not fa_samples and not sample_ids and re.fullmatch(r'[A-Za-z]\d{2,4}_', pref):
            return pref
    return ''


def collect_global_species_prefixes(workdir: Path) -> Set[str]:
    """Collect all synthetic `<SpCode>_` prefixes from parent `Query_sequences_id.txt` if available."""
    prefixes: Set[str] = set()
    for qid in (workdir.parent / 'Query_sequences_id.txt', workdir / 'Query_sequences_id.txt'):
        if not qid.is_file():
            continue
        with qid.open() as fh:
            for line in fh:
                cols = line.rstrip('\n').split('\t')
                if len(cols) >= 4 and cols[3] not in NA_SET:
                    stem = Path(cols[3]).stem
                    if '_' in stem:
                        cand = stem.split('_', 1)[0] + '_'
                        if re.fullmatch(r'(?:s\d+__|[A-Za-z]+\d+_)', cand):
                            prefixes.add(cand)
        break
    return prefixes


def make_prefix_stripper(own_prefix: str, extra_prefixes: Iterable[str] = ()):
    """Return `(strip_short_id, strip_text)` functions for synthetic multi-species prefixes."""
    all_prefixes = sorted({p for p in [own_prefix, *extra_prefixes] if p}, key=len, reverse=True)
    if not all_prefixes:
        return (lambda s: s), (lambda t: t)

    alt = '|'.join(re.escape(p) for p in all_prefixes)
    short_re = re.compile(r'^(?:' + alt + r')(?=[A-Za-z0-9])')
    # Matches `.Species_name.<SpCode>_ProteinID` or standalone `<SpCode>_ProteinID` boundary
    text_re = re.compile(r'(?<![A-Za-z0-9])(?:' + alt + r')(?=[A-Za-z0-9])')

    def strip_short(val: str) -> str:
        if not val or val in NA_SET:
            return val
        return short_re.sub('', val, count=1)

    def strip_text(val: str) -> str:
        if not val:
            return val
        return text_re.sub('', val)

    return strip_short, strip_text


def _extract_archive_if_needed(workdir: Path, name: str) -> None:
    d = workdir / name
    arch = workdir / f'{name}.tar.gz'
    if not d.is_dir() and arch.is_file():
        with tarfile.open(arch, 'r:gz') as tar:
            for member in tar.getmembers():
                rel = member.name.lstrip('./')
                if not rel or '..' in rel.split('/'):
                    continue
                try:
                    tar.extract(member, path=workdir, filter='data')
                except TypeError:
                    tar.extract(member, path=workdir)


def _fasta_ids(path: Optional[str]) -> Set[str]:
    if not path or not os.path.isfile(path):
        return set()
    out: Set[str] = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                out.add(line[1:].split()[0])
    return out


def _gff_locus_proteins(gff_path: Optional[str], gff_type: str = 'gff3') -> Set[str]:
    if not gff_path or not os.path.isfile(gff_path):
        return set()
    try:
        from genomic_context import read_merged_gene_locations
    except ImportError:
        from lib.genomic_context import read_merged_gene_locations
    loc = read_merged_gene_locations(gff_path, gff_type)
    known = set(loc.get('genechrom', {}).keys())
    for pmap in loc.get('position_proteins', {}).values():
        for plist in pmap.values():
            known.update(plist)
    return known


def ensure_raw_inputs_for_postprocess(args) -> None:
    """Before `step4_codonusage`/`step4_compare`/`step4_intron`:
    1. Unpack `.tar.gz` archives if re-running `--force` on an already-packaged `<stem>_dir/`;
    2. Restore raw `<SpCode>_` IDs in `HGTids.txt`/`COREids.txt`/`HGT_final_info.txt` if `args.fl`
       uses `<SpCode>_` headers and `<stem>_dir/` was previously stripped;
    3. Deduplicate `COREids.txt` against `HGTids.txt` and filter to genes present in BOTH
       `args.fl` and `args.gff3`/`gtf`/`gff` (preventing `<10kb` filtered contig genes from
       breaking physical-locus enrichment checks).
    """
    workdir = Path(args.workdir)
    if not workdir.is_dir():
        return
    for sub in ('alignmentdir', 'blastdir', 'treedir'):
        _extract_archive_if_needed(workdir, sub)

    fl_path = getattr(args, 'fl', None)
    gff_path = getattr(args, 'gff3', None) or getattr(args, 'gtf', None) or getattr(args, 'gff', None)
    gff_type = 'gtf' if getattr(args, 'gtf', None) else ('gff3' if getattr(args, 'gff3', None) else 'gff')

    fa_ids = _fasta_ids(fl_path)
    if not fa_ids:
        return
    pref = detect_species_prefix(workdir, fl_path)

    def _to_fa_id(gid: str) -> str:
        if gid in fa_ids:
            return gid
        if pref and (pref + gid) in fa_ids:
            return pref + gid
        return gid

    hgt_p = workdir / 'HGTids.txt'
    hgt_set: Set[str] = set()
    if hgt_p.is_file():
        raw_hgts = []
        for ln in hgt_p.read_text().splitlines():
            g = ln.strip()
            if not g:
                continue
            mg = _to_fa_id(g)
            if mg in fa_ids and mg not in hgt_set:
                hgt_set.add(mg)
                raw_hgts.append(mg)
        _safe_write_text(hgt_p, ''.join(x + '\n' for x in raw_hgts))

    core_p = workdir / 'COREids.txt'
    if core_p.is_file():
        gff_ids = _gff_locus_proteins(gff_path, gff_type) if gff_path else set()
        seen_core: Set[str] = set()
        clean_cores: List[str] = []
        for ln in core_p.read_text().splitlines():
            g = ln.strip()
            if not g:
                continue
            mg = _to_fa_id(g)
            if mg in hgt_set or mg not in fa_ids:
                continue
            if gff_ids and mg not in gff_ids:
                continue
            if mg not in seen_core:
                seen_core.add(mg)
                clean_cores.append(mg)
        _safe_write_text(core_p, ''.join(x + '\n' for x in clean_cores))

    # If HGT_final_info.txt was previously stripped on an earlier run while sp.fl has `pref`,
    # restore raw Shortname/#GeneName temporarily so compare/codonUsage/intron match sp.fl/GFF.
    info_p = workdir / 'HGT_final_info.txt'
    if pref and info_p.is_file():
        lines = [ln for ln in info_p.read_text().splitlines() if ln.strip()]
        if len(lines) > 1:
            hdr = lines[0].split('\t')
            cols = {c.lstrip('#'): i for i, c in enumerate(hdr)}
            gi, si = cols.get('GeneName', 0), cols.get('Shortname', 1)
            changed = False
            out_lines = [lines[0]]
            for ln in lines[1:]:
                parts = ln.split('\t')
                if si < len(parts):
                    sn = parts[si]
                    msn = _to_fa_id(sn)
                    if msn != sn:
                        parts[si] = msn
                        if gi < len(parts) and ('.' + sn + '@@') in parts[gi]:
                            parts[gi] = parts[gi].replace('.' + sn + '@@', '.' + msn + '@@', 1)
                        changed = True
                out_lines.append('\t'.join(parts))
            if changed:
                _safe_write_text(info_p, '\n'.join(out_lines) + '\n')


def _format_dn_rn_intervals_from_db(rows: List[Dict[str, str]], dbpath: Optional[str]) -> None:
    if not rows or not dbpath:
        return
    need = any(
        r.get('Role') in ('asDonor', 'asReceptor') and (
            ('-' not in str(r.get('DNtime', 'NA')) and r.get('DonorTaxid') not in NA_SET) or
            ('-' not in str(r.get('RNtime', 'NA')) and r.get('ReceptorTaxid') not in NA_SET)
        )
        for r in rows
    )
    if not need:
        return
    base = Path(dbpath)
    rdb = base / 'routinedatabase' if (base / 'routinedatabase').is_dir() else base
    tl_file = rdb / 'TimeLine.txt'
    nodes_file = rdb / 'taxdump/nodes.dmp'
    if not (tl_file.is_file() and nodes_file.is_file()):
        return
    try:
        try:
            from .hgt_direction import Taxonomy
        except ImportError:
            from hgt_direction import Taxonomy
        tx = Taxonomy.load(dbpath)
        for r in rows:
            if r.get('Role') not in ('asDonor', 'asReceptor'):
                continue
            for tid_col, time_col in (('DonorTaxid', 'DNtime'), ('ReceptorTaxid', 'RNtime')):
                raw_tid = r.get(tid_col, 'NA')
                if raw_tid in NA_SET:
                    continue
                try:
                    info = tx.age_info(tx.canonical(str(raw_tid)))
                except ValueError:
                    continue
                crown = info['exact_mya']
                lo = crown if crown is not None else (info['lower_mya'] if info['lower_mya'] is not None else (0.0 if info['upper_mya'] is not None else None))
                hi = info['upper_mya']
                if crown is not None and hi is not None and hi > crown:
                    r[time_col] = '%.6g-%.6g' % (crown, hi)
                elif crown is not None:
                    r[time_col] = '%.6g' % crown
                elif lo is not None and hi is not None and hi >= lo:
                    r[time_col] = '%.6g-%.6g' % (lo, hi)
    except Exception:
        pass


def _rewrite_directory_files(directory: Path, strip_short, strip_text, suffix: str) -> None:
    if not directory.is_dir():
        return
    for p in sorted(list(directory.iterdir())):
        if not p.is_file():
            continue
        new_name = strip_text(p.name) if suffix == '.treefile' else (
            strip_short(p.name[:-len(suffix)]) + suffix if p.name.endswith(suffix) else strip_text(p.name)
        )
        content = p.read_text(encoding='utf-8', errors='ignore')
        cleaned = strip_text(content)
        target = directory / new_name
        if target != p and p.exists():
            p.unlink()
        _safe_write_text(target, cleaned, encoding='utf-8')


def prepare_clean_species_pre_vis(args) -> None:
    """Normalize `<stem>_dir/` BEFORE `blocks/visualization` runs:
    - Strip synthetic `<SpCode>_` prefixes across all IDs, tables, trees, alignments, BLAST files;
    - Consolidate `Compare/`, `Codon_usage/`, `Intron/`, `Functional_enrichment/`, and summary
      tables into `compare/` (`compare/intron/`, `compare/codonusage/`, `compare/functional_enrichment/`);
    - Save rich per-gene metadata to `reportdir/gene_metadata.json` & copy direction JSONs/rooted
      trees into `reportdir/direction_evidence/`;
    - Populate `KO`, `ReferenceTree`, and `[Crown-Stem]` `DNtime`/`RNtime`, then slim
      `HGT_final_info.txt` to the exact 32-column schema ending at `DonorRepresentative`.
    """
    workdir = Path(args.workdir)
    if not workdir.is_dir():
        return
    fl_path = getattr(args, 'fl', None)
    dbpath = getattr(args, 'db', None)

    for sub in ('alignmentdir', 'blastdir', 'treedir'):
        _extract_archive_if_needed(workdir, sub)

    own_prefix = detect_species_prefix(workdir, fl_path)
    extra_prefixes = collect_global_species_prefixes(workdir)
    strip_short, strip_text = make_prefix_stripper(own_prefix, extra_prefixes)

    reportdir = workdir / 'reportdir'
    ev_dir = reportdir / 'direction_evidence'
    reportdir.mkdir(parents=True, exist_ok=True)

    # 1. Strip IDs in HGTids.txt & COREids.txt
    for id_fn in ('HGTids.txt', 'COREids.txt'):
        p = workdir / id_fn
        if p.is_file():
            cleaned_ids = list(dict.fromkeys(
                strip_short(ln.strip()) for ln in p.read_text().splitlines() if ln.strip()
            ))
            _safe_write_text(p, ''.join(x + '\n' for x in cleaned_ids))

    # 2. Strip filenames & contents in alignmentdir/, blastdir/, treedir/
    _rewrite_directory_files(workdir / 'alignmentdir', strip_short, strip_text, '.fas')
    if (workdir / 'blastdir').is_dir():
        for bp in sorted(list((workdir / 'blastdir').iterdir())):
            if bp.is_dir():
                shutil.rmtree(bp, ignore_errors=True)
                continue
            if bp.name.endswith('.blast.out'):
                new_bn = strip_short(bp.name[:-10]) + '.blast.out'
            else:
                new_bn = strip_text(bp.name)
            txt = strip_text(bp.read_text(encoding='utf-8', errors='ignore'))
            dst_bp = workdir / 'blastdir' / new_bn
            if dst_bp != bp:
                bp.unlink()
            _safe_write_text(dst_bp, txt, encoding='utf-8')
    _rewrite_directory_files(workdir / 'treedir', strip_short, strip_text, '.treefile')

    # 3. Consolidate evolutionary comparison outputs into `compare/`
    # Handle case-insensitive filesystems (macOS APFS where `Compare` and `compare` share an inode!)
    comp_root = workdir / 'compare'
    old_comp = workdir / 'Compare'
    keep_top_comp = {
        'gene_features.tsv', 'mmsh_features.tsv', 'comparison_summary.tsv',
        'protein_loci.tsv', 'flank_nohit_audit.tsv',
        'HGT_time_info.txt', 'HGT_filtered__flanking_info',
        'HGT_context_filter.tsv', 'HGT_events.txt', 'OGFamily_sources.tsv',
        'intron', 'codonusage', 'functional_enrichment',
    }
    if old_comp.is_dir():
        same_inode = comp_root.exists() and os.path.samefile(old_comp, comp_root)
        if same_inode:
            # Rename Compare -> .compare_case_tmp -> compare so directory entry on disk is lowercase `compare`
            tmp_case = workdir / f'.compare_case_tmp_{os.getpid()}'
            old_comp.rename(tmp_case)
            tmp_case.rename(comp_root)
            for p in list(comp_root.iterdir()):
                if p.name not in keep_top_comp:
                    if p.is_dir():
                        shutil.rmtree(p, ignore_errors=True)
                    else:
                        p.unlink(missing_ok=True)
                elif p.is_file():
                    _safe_write_text(p, strip_text(p.read_text(encoding='utf-8', errors='ignore')))
        else:
            comp_root.mkdir(parents=True, exist_ok=True)
            for fn in ('gene_features.tsv', 'mmsh_features.tsv', 'comparison_summary.tsv',
                       'protein_loci.tsv', 'flank_nohit_audit.tsv'):
                src = old_comp / fn
                if src.is_file():
                    (comp_root / fn).write_text(strip_text(src.read_text(encoding='utf-8', errors='ignore')))
            shutil.rmtree(old_comp, ignore_errors=True)
    else:
        comp_root.mkdir(parents=True, exist_ok=True)
        for p in list(comp_root.iterdir()):
            if p.name not in keep_top_comp:
                if p.is_dir():
                    shutil.rmtree(p, ignore_errors=True)
                else:
                    p.unlink(missing_ok=True)
            elif p.is_file():
                _safe_write_text(p, strip_text(p.read_text(encoding='utf-8', errors='ignore')))

    # 3b. Summary/context tables -> compare/
    for aux_fn in ('HGT_time_info.txt', 'HGT_filtered__flanking_info', 'HGT_context_filter.tsv', 'HGT_events.txt'):
        src = workdir / aux_fn
        dst = comp_root / aux_fn
        if src.is_file():
            _safe_write_text(dst, strip_text(src.read_text(encoding='utf-8', errors='ignore')))
            src.unlink()
        elif dst.is_file():
            _safe_write_text(dst, strip_text(dst.read_text(encoding='utf-8', errors='ignore')))

    if (workdir / 'family_evidence/OGFamily_sources.tsv').is_file():
        (comp_root / 'OGFamily_sources.tsv').write_text(
            strip_text((workdir / 'family_evidence/OGFamily_sources.tsv').read_text(encoding='utf-8', errors='ignore'))
        )

    # 3c. Intron -> compare/intron/ (clean TSVs + vector motif logos only; purge .blast/.fas/.search_cases)
    intron_dst = comp_root / 'intron'
    old_intron = workdir / 'Intron'
    if old_intron.is_dir():
        intron_dst.mkdir(parents=True, exist_ok=True)
        for p in sorted(old_intron.iterdir()):
            if not p.is_file():
                continue
            if p.name.endswith(('.intron_feature.tsv', '.intron_summary.tsv', '.points.tsv')):
                (intron_dst / p.name).write_text(strip_text(p.read_text(encoding='utf-8', errors='ignore')))
            elif p.name.endswith(('.splice_motif.svg', '.splice_motif.pdf', '.splice_motif.png')):
                shutil.copy2(p, intron_dst / p.name)
        shutil.rmtree(old_intron, ignore_errors=True)
    elif intron_dst.is_dir():
        for p in list(intron_dst.iterdir()):
            if p.is_dir() or p.name.endswith(('.blast', '.fas', '.normalized.gff3')):
                if p.is_dir():
                    shutil.rmtree(p, ignore_errors=True)
                else:
                    p.unlink(missing_ok=True)
            elif p.name.endswith(('.tsv',)):
                _safe_write_text(p, strip_text(p.read_text(encoding='utf-8', errors='ignore')))

    # 3d. Codon_usage -> compare/codonusage/ (clean TSVs only; purge Codon_usage.blk & logs)
    codon_dst = comp_root / 'codonusage'
    old_codon = workdir / 'Codon_usage'
    keep_codon_files = {
        'Codon_usage_results.txt', 'Codon_usage_summary.tsv',
        'Codon_usage.id_links.txt', 'MMSH_codon_features.tsv',
    }
    if old_codon.is_dir():
        codon_dst.mkdir(parents=True, exist_ok=True)
        for fn in keep_codon_files:
            src = old_codon / fn
            if src.is_file():
                (codon_dst / fn).write_text(strip_text(src.read_text(encoding='utf-8', errors='ignore')))
        shutil.rmtree(old_codon, ignore_errors=True)
    elif codon_dst.is_dir():
        for p in list(codon_dst.iterdir()):
            if p.name not in keep_codon_files:
                if p.is_dir():
                    shutil.rmtree(p, ignore_errors=True)
                else:
                    p.unlink(missing_ok=True)
            else:
                _safe_write_text(p, strip_text(p.read_text(encoding='utf-8', errors='ignore')))

    # 3e. Functional_enrichment -> compare/functional_enrichment/ (strip prefixes & refresh SHA256 receipts!)
    enr_dst = comp_root / 'functional_enrichment'
    old_enr = workdir / 'Functional_enrichment'
    if old_enr.is_dir():
        if enr_dst.exists():
            shutil.rmtree(enr_dst, ignore_errors=True)
        shutil.move(str(old_enr), str(enr_dst))
    if enr_dst.is_dir():
        # Purge heavy intermediate search caches inside functional_enrichment
        for junk in (
            enr_dst / 'annotation/.search_cases',
            enr_dst / 'annotation/queries.faa',
            enr_dst / 'annotation/diamond.log',
        ):
            if junk.is_dir():
                shutil.rmtree(junk, ignore_errors=True)
            elif junk.is_file():
                junk.unlink(missing_ok=True)
        for tsv_p in enr_dst.glob('*.tsv'):
            _safe_write_text(tsv_p, strip_text(tsv_p.read_text(encoding='utf-8', errors='ignore')))
        ann_rep = enr_dst / 'annotation/annotation_report.json'
        if ann_rep.is_file():
            _safe_write_text(ann_rep, strip_text(ann_rep.read_text(encoding='utf-8', errors='ignore')))
        enr_json_p = enr_dst / 'enrichment.json'
        status_json_p = enr_dst / 'status.json'
        if enr_json_p.is_file():
            enr_obj = json.loads(strip_text(enr_json_p.read_text(encoding='utf-8', errors='ignore')))
            new_in_sha = {}
            for rel_k in list((enr_obj.get('input_sha256') or {}).keys()):
                mapped_rel = 'compare/' + rel_k[len('Compare/'):] if rel_k.startswith('Compare/') else rel_k
                cand_f = workdir / mapped_rel
                if cand_f.is_file():
                    new_in_sha[mapped_rel] = _sha256_file(cand_f)
            enr_obj['input_sha256'] = new_in_sha
            if ann_rep.is_file():
                enr_obj['annotation_report_sha256'] = _sha256_file(ann_rep)
            _safe_write_text(enr_json_p, json.dumps(enr_obj, indent=2, ensure_ascii=False) + '\n')
            if status_json_p.is_file():
                st_obj = json.loads(status_json_p.read_text())
                if st_obj.get('status') == 'DONE':
                    st_obj['result_sha256'] = _sha256_file(enr_json_p)
                    _safe_write_text(status_json_p, json.dumps(st_obj, indent=2, ensure_ascii=False) + '\n')

    # 4. Process HGT_final_info.txt: save report sidecar metadata, relocate direction evidence,
    #    resolve KO + ReferenceTree + [Crown-Stem] DNtime/RNtime, strip prefixes, and slim to 32 columns!
    info_p = workdir / 'HGT_final_info.txt'
    if not info_p.is_file():
        return

    try:
        from .ko_resolver import resolve_ko_from_annotations
    except ImportError:
        from ko_resolver import resolve_ko_from_annotations

    raw_lines = [ln for ln in info_p.read_text().splitlines() if ln.strip()]
    if not raw_lines:
        _safe_write_text(info_p, '\t'.join(CLEAN_FINAL_COLUMNS) + '\n')
        return

    reader = csv.DictReader(io.StringIO('\n'.join(raw_lines) + '\n'), delimiter='\t')
    orig_fields = [c.lstrip('#') for c in (reader.fieldnames or [])]
    rows = [{k.lstrip('#'): v for k, v in r.items()} for r in reader]

    # Also read functional_annotation/metadata_evidence.json if present before cleanup
    fa_meta_by_gene = {}
    fa_ev_p = workdir / 'functional_annotation/metadata_evidence.json'
    if fa_ev_p.is_file():
        try:
            for item in json.loads(fa_ev_p.read_text()).get('rows', []):
                g = strip_text(item.get('gene', ''))
                if g:
                    fa_meta_by_gene[g] = item.get('annotation') or {}
        except (OSError, ValueError):
            pass

    _format_dn_rn_intervals_from_db(rows, dbpath)

    existing_gene_meta = {}
    gene_meta_p = reportdir / 'gene_metadata.json'
    if gene_meta_p.is_file():
        try:
            existing_gene_meta = json.loads(gene_meta_p.read_text()).get('genes', {})
        except (OSError, ValueError):
            existing_gene_meta = {}

    if rows or (workdir / 'HGT_direction').is_dir() or ev_dir.is_dir():
        ev_dir.mkdir(parents=True, exist_ok=True)

    # Migrate ALL files from HGT_direction/ into reportdir/direction_evidence/ BEFORE visualization runs,
    # strip synthetic prefixes from .nwk/.json/.treefile, rewrite internal HGT_direction/ paths inside *.json,
    # and delete HGT_direction/ immediately so report_interactive never sees unstripped trees or stale paths.
    old_hgt_dir = workdir / 'HGT_direction'
    if old_hgt_dir.is_dir():
        for src_ev in sorted(old_hgt_dir.iterdir()):
            if src_ev.is_file():
                dst_ev = ev_dir / src_ev.name
                _safe_write_text(dst_ev, strip_text(src_ev.read_text(encoding='utf-8', errors='ignore')), encoding='utf-8')
        shutil.rmtree(old_hgt_dir, ignore_errors=True)

    ev_json_cache: Dict[str, dict] = {}
    if ev_dir.is_dir():
        for ev_f in sorted(ev_dir.iterdir()):
            if not ev_f.is_file():
                continue
            raw_txt = strip_text(ev_f.read_text(encoding='utf-8', errors='ignore'))
            if ev_f.suffix == '.json':
                try:
                    ev_obj = json.loads(raw_txt)
                    if isinstance(ev_obj, dict):
                        for pkey in ('DirectionEvidence', 'RootedTree', 'RootAlternatives', 'GeneTreeSimplified'):
                            pval = ev_obj.get(pkey)
                            if isinstance(pval, str) and pval not in NA_SET:
                                bn = os.path.basename(pval)
                                if (ev_dir / bn).is_file() or pval.startswith('HGT_direction/'):
                                    ev_obj[pkey] = 'reportdir/direction_evidence/' + bn
                        ref_v = ev_obj.get('ReferenceTree')
                        if isinstance(ref_v, str) and ref_v not in NA_SET and not ref_v.startswith('treedir.tar.gz::'):
                            ev_obj['ReferenceTree'] = 'treedir.tar.gz::treedir/' + strip_text(os.path.basename(ref_v))
                        raw_txt = json.dumps(ev_obj, indent=2, ensure_ascii=False) + '\n'
                        ev_json_cache[ev_f.name] = ev_obj
                except (OSError, ValueError):
                    pass
            _safe_write_text(ev_f, raw_txt, encoding='utf-8')

    slim_rows: List[List[str]] = []
    for r in rows:
        clean_gname = strip_text(r.get('GeneName', ''))
        clean_short = strip_short(r.get('Shortname', ''))
        r['GeneName'] = clean_gname
        r['Shortname'] = clean_short
        for seq_col in ('MSMH_OUT', 'MSMH_IN', 'ParalogRep', 'DonorRepresentative'):
            if r.get(seq_col) not in NA_SET:
                r[seq_col] = strip_text(r[seq_col]) if seq_col != 'ParalogRep' else strip_short(r[seq_col])

        # Populate KO offline when NA
        if r.get('KO', 'NA') in NA_SET:
            ko_val, ko_src, ko_st, ko_ev = resolve_ko_from_annotations(
                kegg_term=r.get('KEGGTerm', 'NA'),
                go_term=r.get('GOTerm', 'NA'),
                description=r.get('Description', 'NA'),
                existing_ko='NA',
            )
            if ko_val not in NA_SET:
                r['KO'] = ko_val
                r['KOSource'] = ko_src
                r['KOStatus'] = ko_st
                r['KOEvidence'] = ko_ev

        # Relocate DirectionEvidence & RootedTree into reportdir/direction_evidence/
        prev_meta = dict(existing_gene_meta.get(clean_short) or {})
        prev_meta.update(fa_meta_by_gene.get(clean_gname) or {})
        for keep_m in ('Description', 'DescriptionSource', 'DescriptionEvidence',
                       'KOSource', 'KOStatus', 'KOEvidence', 'DirectionScore',
                       'DirectionStatus', 'RootStatus', 'RootScenarios', 'InformativeRoots',
                       'DirectionPreference', 'FamilySource', 'EXFamilyStatus', 'EXEvidence'):
            if r.get(keep_m) not in NA_SET:
                prev_meta[keep_m] = r[keep_m]

        ev_bn = os.path.basename(r.get('DirectionEvidence', '')) if r.get('DirectionEvidence') not in NA_SET else ''
        ev_doc = ev_json_cache.get(ev_bn) or {}
        for dir_col in ('DirectionEvidence', 'RootedTree', 'RootAlternatives'):
            rel_val = r.get(dir_col, 'NA')
            if rel_val in NA_SET:
                rel_val = ev_doc.get(dir_col) or prev_meta.get(dir_col) or 'NA'
            if rel_val not in NA_SET:
                bn = os.path.basename(str(rel_val))
                dst_p = ev_dir / bn
                src_p = workdir / str(rel_val)
                if not dst_p.is_file() and src_p.is_file():
                    _safe_write_text(dst_p, strip_text(src_p.read_text(encoding='utf-8', errors='ignore')), encoding='utf-8')
                if dst_p.is_file():
                    r[dir_col] = 'reportdir/direction_evidence/' + bn
                    prev_meta[dir_col] = r[dir_col]
        if r.get('RootedTree') not in NA_SET:
            prev_meta['RootedTreeLocal'] = r['RootedTree']
        existing_gene_meta[clean_short] = prev_meta

        # Populate ReferenceTree -> exact path inside treedir.tar.gz
        expected_tf = f'{clean_gname}.treefile'
        if (workdir / 'treedir' / expected_tf).is_file():
            r['ReferenceTree'] = f'treedir.tar.gz::treedir/{expected_tf}'
        elif r.get('ReferenceTree', 'NA') not in NA_SET:
            base_tf = strip_text(os.path.basename(r['ReferenceTree'].split('::')[-1]))
            r['ReferenceTree'] = f'treedir.tar.gz::treedir/{base_tf}'
        else:
            r['ReferenceTree'] = f'treedir.tar.gz::treedir/{expected_tf}'

        # Map legacy OG1157Term -> OGFamily if OGFamily column wasn't renamed yet
        if 'OGFamily' not in r and 'OG1157Term' in r:
            r['OGFamily'] = r['OG1157Term']

        slim_rows.append([
            r.get(col.lstrip('#'), 'NA') if r.get(col.lstrip('#'), '') != '' else 'NA'
            for col in CLEAN_FINAL_COLUMNS
        ])

    _safe_write_text(gene_meta_p, json.dumps({'schema': 1, 'genes': existing_gene_meta}, indent=2, ensure_ascii=False) + '\n')

    buf = io.StringIO()
    writer = csv.writer(buf, delimiter='\t', lineterminator='\n')
    writer.writerow(CLEAN_FINAL_COLUMNS)
    writer.writerows(slim_rows)
    _safe_write_text(info_p, buf.getvalue(), encoding='utf-8')


def _pack_dir_to_targz(workdir: Path, dirname: str) -> None:
    src_dir = workdir / dirname
    arch_path = workdir / f'{dirname}.tar.gz'
    if not src_dir.is_dir() and arch_path.is_file():
        return
    src_dir.mkdir(parents=True, exist_ok=True)
    tmp_arch = workdir / f'.{dirname}.tar.gz.tmp.{os.getpid()}'
    try:
        with tmp_arch.open('wb') as raw_fh:
            with gzip.GzipFile(filename='', mode='wb', fileobj=raw_fh, mtime=0) as gz_fh:
                with tarfile.open(mode='w', fileobj=gz_fh) as tar:
                    dir_info = tarfile.TarInfo(name=dirname)
                    dir_info.type = tarfile.DIRTYPE
                    dir_info.mode = 0o755
                    dir_info.mtime = 0
                    tar.addfile(dir_info)
                    for p in sorted(src_dir.rglob('*')):
                        if not p.is_file():
                            continue
                        rel = f'{dirname}/{p.relative_to(src_dir).as_posix()}'
                        data = p.read_bytes()
                        ti = tarfile.TarInfo(name=rel)
                        ti.size = len(data)
                        ti.mode = 0o644
                        ti.mtime = 0
                        tar.addfile(ti, io.BytesIO(data))
        os.replace(tmp_arch, arch_path)
    finally:
        if tmp_arch.exists():
            tmp_arch.unlink(missing_ok=True)
    shutil.rmtree(src_dir, ignore_errors=True)


def finalize_clean_species_post_vis(args) -> None:
    """After `blocks/visualization` finishes writing `reportdir/` and `HGT_report.html`:
    1. Compress `alignmentdir/`, `blastdir/`, `treedir/` into `.tar.gz` and delete raw dirs;
    2. Ensure `compare/` and `reportdir/` exist cleanly (even on 0-HGT species);
    3. Purge ALL intermediate caches and hidden files so `<stem>_dir/` root has ONLY the 9 items.
    """
    workdir = Path(args.workdir)
    if not workdir.is_dir():
        return
    (workdir / 'compare').mkdir(parents=True, exist_ok=True)
    (workdir / 'reportdir').mkdir(parents=True, exist_ok=True)
    for id_fn in ('HGTids.txt', 'COREids.txt'):
        if not (workdir / id_fn).is_file():
            (workdir / id_fn).write_text('')
    if not (workdir / 'HGT_report.html').is_file():
        stem = re.sub(r'^[A-Za-z]+\d+_', '', workdir.name.removesuffix('_dir'))
        (workdir / 'HGT_report.html').write_text(
            '<!doctype html><html lang="en"><head><meta charset="utf-8">'
            f'<title>{stem} | HGT results</title></head><body><main>'
            f'<h1>{stem}</h1><p>0 HGT candidates retained after genomic context filtering.</p>'
            '</main></body></html>\n'
        )

    for dirname in ('alignmentdir', 'blastdir', 'treedir'):
        _pack_dir_to_targz(workdir, dirname)

    # Remove any non-deliverable files/directories from <stem>_dir/ root
    is_species_dir = workdir.name.endswith('_dir') or bool(getattr(args, 'is_species_deliverable_dir', False))
    if is_species_dir:
        for entry in list(workdir.iterdir()):
            if entry.name in ALLOWED_ROOT_ITEMS:
                continue
            if entry.is_symlink() or entry.is_file():
                entry.unlink(missing_ok=True)
            elif entry.is_dir():
                shutil.rmtree(entry, ignore_errors=True)
    else:
        disposable = {
            'Compare', 'Codon_usage', 'Intron', 'Functional_enrichment', 'report',
            'HGT_direction', 'ex_families', 'family_evidence', 'functional_annotation',
            'reference_sequences', 'timeHGT', '.search_cases',
            'HGT_time_info.txt', 'HGT_time_skipped.tsv', 'HGT_timeline_audit.json',
            'HGT_filtered__flanking_info', 'HGT_filtered__flanking_info.svg',
            'HGT_context_filter.tsv', 'HGT_events.txt', 'HGT.fa',
        }
        for name in disposable:
            target = workdir / name
            if target.is_symlink() or target.is_file():
                target.unlink(missing_ok=True)
            elif target.is_dir():
                shutil.rmtree(target, ignore_errors=True)
