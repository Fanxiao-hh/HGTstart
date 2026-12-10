"""Taxon-agnostic Dual-Scope Cohort-LCA HGT consolidation for multi-species runs.

Why Dual-Scope is mathematically necessary in multi-species cohorts:
  1. Scope 1 (Focal-Species Scope, `-opt self`):
     Evaluates each query species with only that species (or genus) excluded from
     `ingroup`. Captures recent and subclade-specific horizontal transfers with
     high specificity, while all other species in the cohort remain in `ingroup`.
  2. The Pan-Cohort Descendant Self-Saturation Problem:
     When an ancient horizontal transfer entered the common ancestor of a
     multi-species cohort (e.g., Viridiplantae/Archaeplastida, Fungi, Metazoa,
     Stramenopiles, or a bacterial phylum) and was subsequently inherited
     vertically by dozens of extant species in the cohort, single-species
     `ingroup` contains all those sister recipient species. Their high mutual
     sequence identity inflates `S_in` / deflates `E_in`, attenuating single-tier
     `AI`, `hU`, and prefilter `-phu` margins even though the entire cohort
     clade nests monophyletically inside an exogenous donor lineage!
  3. Scope 2 (Ancestral Cohort-LCA Scope, `-opt <LCA(cohort)>`):
     Automatically computes the Lowest Common Ancestor clade of the input
     multi-species cohort from `nodes.dmp`/`names.dmp` (ignoring overly broad
     universal roots such as `Eukaryota` or `cellular organisms`). For
     multi-species non-CORE gene trees (`0%` overlap with Step-0 BUSCO CORE
     markers, spanning >=2 distinct cohort species), Scope 2 re-evaluates
     rooted clade nesting and homology differentials with fellow cohort
     members placed in `skip` (preserving non-cohort sister clades as true
     vertical `ingroup` controls so conserved vertical families still score
     `AI < 0` and yield 0 false positives) under the identical chromosomal
     flanking-synteny gate (`-flank-n`, `-txr`), and deterministically unions
     `Scope 1 U Scope 2` into `HGT_final_info.txt` and `HGTids.txt`.
"""
from __future__ import annotations

import copy
import csv
import json
import os
import re
import shutil
from typing import Iterable, Optional

import presets


_TAXID_AT_RE = re.compile(r'@@(\d+)\b')
_LEAF_SHORT_RE = re.compile(r'([A-Za-z0-9_.-]+)@@\d+\b')


def _extract_taxids_from_text(text: str) -> set[int]:
    return {int(m.group(1)) for m in _TAXID_AT_RE.finditer(text)}


def _extract_leaf_shortnames_from_text(text: str) -> set[str]:
    shorts: set[str] = set()
    for m in _LEAF_SHORT_RE.finditer(text):
        tok = m.group(1)
        shorts.add(tok)
        if '.' in tok and '--' in tok:
            # Kingdom--Phylum--Species.Shortname@@taxid -> Shortname
            prefix, rest = tok.split('.', 1)
            if '--' in prefix and rest:
                shorts.add(rest)
    return shorts


def _load_all_cohort_core_identifiers(workdir: str, args) -> tuple[set[str], set[str]]:
    """Return (core_nids, core_shortnames) across Step-0 CORE files for this run."""
    import caller_steps as cs

    core_nids: set[str] = set()
    core_shortnames: set[str] = set()

    qid_path = os.path.join(workdir, 'Query_sequences_id.txt')
    qid_rows = {r[0]: r for r in cs.read_qid(qid_path)} if os.path.isfile(qid_path) else {}

    # 1. Check prepared/coregene if inside .hgtstart6/global
    parent = os.path.dirname(os.path.abspath(workdir))
    prepared = os.path.join(parent, 'prepared')
    if os.path.isdir(prepared) and qid_rows:
        multi = bool(getattr(args, 'fls', None) and len(getattr(args, 'fls', [])) > 1)
        loaded = cs.load_step0_core_nids(
            prepared, qid_rows, fls=getattr(args, 'fls', None), multi=multi
        )
        core_nids.update(loaded)

    # 2. Check workdir/COREids.txt and per-species <stem>_dir/COREids.txt
    cand_files = [os.path.join(workdir, 'COREids.txt')]
    fls = getattr(args, 'fls', None) or []
    if fls:
        for stem in cs.resolve_fl_stems(fls):
            cand_files.append(os.path.join(workdir, stem + '_dir', 'COREids.txt'))

    for cp in cand_files:
        if os.path.isfile(cp):
            with open(cp, 'r', encoding='utf-8', errors='replace') as f:
                for line in f:
                    s = line.strip()
                    if s:
                        core_shortnames.add(s)

    for nid, row in qid_rows.items():
        short = row[2] if len(row) > 2 else ''
        defn = row[1] if len(row) > 1 else ''
        if nid in core_nids and short:
            core_shortnames.add(short)
        elif short in core_shortnames or defn in core_shortnames:
            core_nids.add(nid)

    return core_nids, core_shortnames


def is_multispecies_noncore_subgroup(
    members: Iterable[str],
    qid_rows: dict[str, list[str]],
    cohort_taxids: set[int],
    core_nids: Iterable[str],
) -> bool:
    """Return True iff `members` has 0 CORE overlap and spans >=2 cohort taxids."""
    core_set = set(core_nids)
    seen_cohort_tids: set[int] = set()
    for m in members:
        if m in core_set:
            return False
        tids = _extract_taxids_from_text(m)
        row = qid_rows.get(m)
        if row:
            tids |= _extract_taxids_from_text(row[0])
            if len(row) > 1:
                tids |= _extract_taxids_from_text(row[1])
        seen_cohort_tids |= (tids & cohort_taxids)
    return len(seen_cohort_tids) >= 2


def select_scope2_candidate_trees(
    workdir: str,
    cohort_taxids: set[int],
    core_nids: set[str],
    core_shortnames: set[str],
    scope1_retained_shortnames: set[str],
) -> list[str]:
    """Select non-CORE `.treefile` names spanning >=2 cohort species with unretained members."""
    import caller_steps as cs

    treedir = os.path.join(workdir, 'treedir')
    if not os.path.isdir(treedir):
        return []

    qid_path = os.path.join(workdir, 'Query_sequences_id.txt')
    qid_rows = {r[0]: r for r in cs.read_qid(qid_path)} if os.path.isfile(qid_path) else {}
    defn_to_nid = {r[1]: r[0] for r in qid_rows.values() if len(r) > 1}
    nid_to_short = {r[0]: (r[2] if len(r) > 2 else r[0]) for r in qid_rows.values()}

    # Map tree basename -> all group member NIDs from groups/groups.tsv when available
    groups_path = os.path.join(workdir, 'groups', 'groups.tsv')
    tree_to_group_nids: dict[str, set[str]] = {}
    if os.path.isfile(groups_path):
        groups, _ = cs.read_groups_tsv(groups_path)
        by_src: dict[str, set[str]] = {}
        for _rep, members, src in groups:
            by_src.setdefault(str(src), set()).update(members)
        for rep, members, src in groups:
            fam_members = by_src.get(str(src), set(members))
            for m in list(members) + [rep]:
                r = qid_rows.get(m)
                tf = (r[1] if r and len(r) > 1 else m) + '.treefile'
                tree_to_group_nids.setdefault(tf, set()).update(fam_members)

    selected: list[str] = []
    for fname in sorted(os.listdir(treedir)):
        if not fname.endswith('.treefile'):
            continue
        stem = fname[:-len('.treefile')]
        rep_nid = defn_to_nid.get(stem, stem)
        if rep_nid in core_nids or stem in core_shortnames:
            continue

        tpath = os.path.join(treedir, fname)
        try:
            with open(tpath, 'r', encoding='utf-8', errors='replace') as f:
                nwk = f.read()
        except OSError:
            continue

        # Reject if any Step-0 CORE identifier appears on this tree or in its family
        if _extract_leaf_shortnames_from_text(fname) & core_shortnames:
            continue
        grp_nids = set(tree_to_group_nids.get(fname, ()))
        if rep_nid in qid_rows:
            grp_nids.add(rep_nid)
        if grp_nids & core_nids:
            continue
        if any((nid_to_short.get(n, '') in core_shortnames) for n in grp_nids):
            continue
        if _extract_leaf_shortnames_from_text(nwk) & core_shortnames:
            continue

        tree_tids = _extract_taxids_from_text(nwk)
        for n in grp_nids:
            tree_tids |= _extract_taxids_from_text(n)
            row = qid_rows.get(n)
            if row and len(row) > 1:
                tree_tids |= _extract_taxids_from_text(row[1])

        cohort_present = tree_tids & cohort_taxids
        if len(cohort_present) < 2:
            continue

        # Check whether at least one cohort query member in this family/tree is
        # not yet retained in Scope 1
        candidate_shorts = {nid_to_short[n] for n in grp_nids if n in nid_to_short}
        if not candidate_shorts or not candidate_shorts.issubset(scope1_retained_shortnames):
            selected.append(fname)

    return selected


def merge_scope1_and_scope2_tables(
    header: list[str],
    scope1_rows: list[list[str]],
    scope2_rows: list[list[str]],
    core_shortnames: Iterable[str] = (),
) -> tuple[list[list[str]], list[list[str]]]:
    """Deterministically union Scope-1 and Scope-2 HGT_final_info rows.

    Invariants:
      - Scope-1 rows are preserved verbatim in original order (`Scope 1` takes
        strict precedence whenever a locus passes both scopes).
      - A Scope-2 row is appended iff its `(GeneName, Shortname)` and `Shortname`
        are absent from Scope 1 AND absent from `core_shortnames` (`0` CORE leakage).
      - Returns `(merged_rows, added_scope2_rows)`.
    """
    col_map = {c.lstrip('#'): i for i, c in enumerate(header)}
    g_idx = col_map.get('GeneName', 0)
    s_idx = col_map.get('Shortname', 1)

    core_set = set(core_shortnames)
    seen_shorts: set[str] = set()
    seen_genes: set[str] = set()
    merged: list[list[str]] = []

    for row in scope1_rows:
        g = row[g_idx].strip() if len(row) > g_idx else ''
        s = row[s_idx].strip() if len(row) > s_idx else ''
        if s:
            seen_shorts.add(s)
        if g:
            seen_genes.add(g)
        merged.append(list(row))

    added: list[list[str]] = []
    for row in scope2_rows:
        if len(row) <= max(g_idx, s_idx):
            continue
        g = row[g_idx].strip()
        s = row[s_idx].strip()
        if not s and not g:
            continue
        if s in core_set or g in core_set:
            continue
        if (s and s in seen_shorts) or (g and g in seen_genes):
            continue
        # Pad or trim to exact header width
        norm = list(row[:len(header)])
        if len(norm) < len(header):
            norm.extend(['NA'] * (len(header) - len(norm)))
        if s:
            seen_shorts.add(s)
        if g:
            seen_genes.add(g)
        merged.append(norm)
        added.append(norm)

    return merged, added


def _read_tsv_header_and_rows(path: str) -> tuple[list[str], list[list[str]]]:
    if not os.path.isfile(path):
        return [], []
    header: list[str] = []
    rows: list[list[str]] = []
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        for raw in f:
            line = raw.rstrip('\n')
            if not line.strip():
                continue
            parts = line.split('\t')
            if not header and (line.startswith('#') or parts[0] == 'GeneName'):
                header = parts
            else:
                rows.append(parts)
    return header, rows


def _relocate_scope2_artifacts(
    scope2_dir: str,
    workdir: str,
    header: list[str],
    added_rows: list[list[str]],
) -> None:
    """Copy relative evidence files referenced by added Scope-2 rows into workdir."""
    if not added_rows or not header:
        return
    col_map = {c.lstrip('#'): i for i, c in enumerate(header)}
    path_cols = [
        col_map[c] for c in (
            'ReferenceTree', 'DirectionEvidence', 'GeneTreeSimplified',
            'RootedTree', 'RootAlternatives',
        )
        if c in col_map
    ]
    if not path_cols:
        return

    dest_sub = os.path.join(workdir, 'reportdir', 'dual_scope_lca')
    for row in added_rows:
        for idx in path_cols:
            if idx >= len(row):
                continue
            val = row[idx].strip()
            if not val or val in ('NA', 'N/A', '.') or os.path.isabs(val):
                continue
            src = os.path.join(scope2_dir, val)
            if os.path.isfile(src):
                rel_dst = os.path.join('reportdir', 'dual_scope_lca', val)
                abs_dst = os.path.join(workdir, rel_dst)
                os.makedirs(os.path.dirname(abs_dst), exist_ok=True)
                if not os.path.isfile(abs_dst):
                    shutil.copy2(src, abs_dst)
                row[idx] = rel_dst


def run_cohort_lca_scope2(args) -> Optional[dict]:
    """Execute Scope-2 Cohort-LCA ancestral pass and union into HGT_final_info.txt.

    Safe no-op returning None when:
      - `-dual-scope` is `off` (default when `-preset` is omitted),
      - User forced an explicit single-scope `-opt/--optional` (with `-dual-scope auto`),
      - Single-species mode (`N = 1`, e.g. `singlegenome`, where `LCA == self`), or
      - Cohort taxids climb to an overly broad universal root (`Eukaryota`, `root`).
    """
    import caller_steps as cs

    lca = presets.resolve_run_cohort_lca(args)
    if lca is None:
        return None

    workdir = os.path.abspath(args.workdir)
    info_path = os.path.join(workdir, 'HGT_final_info.txt')
    s1_header, s1_rows = _read_tsv_header_and_rows(info_path)

    col_map = {c.lstrip('#'): i for i, c in enumerate(s1_header)} if s1_header else {}
    s_idx = col_map.get('Shortname', 1)
    s1_shorts = {r[s_idx].strip() for r in s1_rows if len(r) > s_idx and r[s_idx].strip()}

    core_nids, core_shorts = _load_all_cohort_core_identifiers(workdir, args)
    cohort_taxids = set(lca.distinct_taxids)

    cand_trees = select_scope2_candidate_trees(
        workdir=workdir,
        cohort_taxids=cohort_taxids,
        core_nids=core_nids,
        core_shortnames=core_shorts,
        scope1_retained_shortnames=s1_shorts,
    )

    summary = {
        'dual_scope': presets.normalize_dual_scope(getattr(args, 'dual_scope', 'auto')),
        'preset': getattr(args, 'preset', None),
        'cohort_lca_taxid': lca.taxid,
        'cohort_lca_name': lca.name,
        'cohort_lca_rank': lca.rank,
        'distinct_species_count': len(lca.distinct_taxids),
        'candidate_multi_species_trees': len(cand_trees),
        'scope1_retained': len(s1_rows),
        'scope2_added': 0,
        'total_retained': len(s1_rows),
        'core_identifiers_guarded': len(core_shorts) + len(core_nids),
    }

    summary_path = os.path.join(workdir, 'HGT_dual_scope_summary.json')
    if not cand_trees:
        with open(summary_path, 'w', encoding='utf-8') as f:
            json.dump(summary, f, indent=2, sort_keys=True)
            f.write('\n')
        return summary

    # Stage isolated sub-workspace .dual_scope_lca/ sharing read-only Step-1 artifacts
    scope2_dir = os.path.join(workdir, '.dual_scope_lca')
    if os.path.isdir(scope2_dir):
        shutil.rmtree(scope2_dir)
    os.makedirs(os.path.join(scope2_dir, 'treedir'), exist_ok=True)

    for shared_item in (
        'Query_sequences_id.txt', 'Database_sequences_id.txt',
        'blastdir', 'alignmentdir', 'filesdir', 'groups',
    ):
        src_p = os.path.join(workdir, shared_item)
        dst_p = os.path.join(scope2_dir, shared_item)
        if os.path.exists(src_p) and not os.path.exists(dst_p):
            os.symlink(src_p, dst_p)

    src_td = os.path.join(workdir, 'treedir')
    dst_td = os.path.join(scope2_dir, 'treedir')
    for tf in cand_trees:
        os.symlink(os.path.join(src_td, tf), os.path.join(dst_td, tf))

    # Build Scope-2 inferHGT command with `-opt <lca.name>` and identical synteny/metric gates
    pj = getattr(args, 'pj', 1) or 1
    cmd = [
        cs.block('inferHGT'), *cs.homolog_sampling_args(args),
        '-dbpath', args.db,
        '-pp', scope2_dir,
        '-fp', scope2_dir,
        '-dir', dst_td,
        '-gnm', args.gnm or '',
        '-fl', args.fl or '',
        '-thd', str(max(1, int(args.th) * int(pj))),
        '-target', getattr(args, 'target_resolved', '') or '',
        '-sst', str(getattr(args, 'sst', None) or 'mmseqs'),
        '-opt', lca.name,
    ]
    if getattr(args, 'singleseq_mode', False):
        cmd.append('-singleseq')
    if getattr(args, 'gff3', None):
        cmd += ['-gff3', args.gff3]
    elif getattr(args, 'gtf', None):
        cmd += ['-gtf', args.gtf]
    elif getattr(args, 'gff', None):
        cmd += ['-gff', args.gff]
    if getattr(args, 'nofilter', False):
        cmd.append('--nofilter')
    cmd += [
        '--root-method', getattr(args, 'root_method', 'mad'),
        '--root-window', str(getattr(args, 'root_window', 0.05)),
    ]
    if getattr(args, 'root_outgroup', None):
        cmd += ['--root-outgroup', os.path.abspath(args.root_outgroup)]
    if getattr(args, 'gtdb_tip_taxa', None):
        cmd += ['--gtdb-tip-taxa', os.path.abspath(args.gtdb_tip_taxa)]
    if getattr(args, 'timetree_dir', None):
        cmd += ['--timetree-dir', os.path.abspath(args.timetree_dir)]
    if getattr(args, 'direction_outgroup_assist', False):
        cmd.append('--direction-outgroup-assist')
    if getattr(args, 'direction_local_dtl', False):
        cmd.append('--direction-local-dtl')
    if getattr(args, 'donor', None) is not None:
        cmd += ['-don', args.donor]
    if getattr(args, 'cutoff', 0.0) != 0.0:
        cmd += ['-cut', str(args.cutoff)]
    if getattr(args, 'ignore', ''):
        cmd += ['-ign', args.ignore]
    cmd += [
        '-ssn', str(args.ssnode),
        '-asn', str(args.asnode),
        '-ogs', str(args.outgroupsize),
        '-mrn', str(args.minimalReceptorNumber),
        '-mdn', str(args.minimalDonorNumber),
        '-minAI', str(args.minAI),
        '-minHU', str(args.minHU),
        '-minHBL', str(args.minHBL),
        '-minCH', str(args.minCH),
    ]
    import orphan_ai
    cmd += orphan_ai.forward_args(args)
    if getattr(args, 'taxonresolution', 3) != 3:
        cmd += ['-txr', str(args.taxonresolution)]
    if getattr(args, 'flank_n', 1) != 1:
        cmd += ['-fn', str(args.flank_n)]
    if getattr(args, 'fat', False):
        cmd.append('-fat')

    print(
        '[dual-scope] running Scope-2 Ancestral Cohort-LCA pass (-opt %s [taxid=%d]) across %d multi-species non-CORE tree(s)'
        % (lca.name, lca.taxid, len(cand_trees)),
        flush=True,
    )
    cs.run(cmd)

    s2_info = os.path.join(scope2_dir, 'HGT_final_info.txt')
    s2_header, s2_rows = _read_tsv_header_and_rows(s2_info)
    eff_header = s1_header or s2_header
    if eff_header and s2_rows:
        merged_rows, added_rows = merge_scope1_and_scope2_tables(
            header=eff_header,
            scope1_rows=s1_rows,
            scope2_rows=s2_rows,
            core_shortnames=core_shorts,
        )
        if added_rows:
            _relocate_scope2_artifacts(scope2_dir, workdir, eff_header, added_rows)
            with open(info_path, 'w', encoding='utf-8', newline='') as f:
                w = csv.writer(f, delimiter='\t', lineterminator='\n')
                w.writerow(eff_header)
                w.writerows(merged_rows)
            eff_col = {c.lstrip('#'): i for i, c in enumerate(eff_header)}
            eff_s_idx = eff_col.get('Shortname', 1)
            hgt_ids = sorted({
                r[eff_s_idx].strip()
                for r in merged_rows
                if len(r) > eff_s_idx and r[eff_s_idx].strip()
            })
            with open(os.path.join(workdir, 'HGTids.txt'), 'w', encoding='utf-8') as f:
                for hid in hgt_ids:
                    f.write(hid + '\n')
            summary['scope2_added'] = len(added_rows)
            summary['total_retained'] = len(merged_rows)
            print(
                '[dual-scope] merged %d ancestral Cohort-LCA HGT locus/loci (Scope 1=%d + Scope 2=%d -> %d total; 0 CORE overlap)'
                % (len(added_rows), len(s1_rows), len(added_rows), len(merged_rows)),
                flush=True,
            )

    with open(summary_path, 'w', encoding='utf-8') as f:
        json.dump(summary, f, indent=2, sort_keys=True)
        f.write('\n')
    return summary
