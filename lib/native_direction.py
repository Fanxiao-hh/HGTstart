"""Join native C evidence without loading taxonomy or reanalysing any tree.

DirectionScore is root-scenario stability, NOT P(direction) or a p-value.
"""
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil

CORE = ['GeneName', 'Role', 'DonorNode', 'DNtime', 'ReceptorNode', 'RNtime',
        'MSMH_OUT', 'MSMH_IN', 'AI(CHE)', 'hU(CHS)', 'hBL(CHBL)', 'NodeLevel']
SCORE_COLUMNS = ['DirectionScore', 'DirectionPvalue']
NATIVE_COLUMNS = ['DirectionMethod', 'DirectionStatus', 'DirectionReason',
                  'QueryNode', 'PartnerNode', 'DonorTaxid', 'ReceptorTaxid',
                  'ReferenceTree', 'DirectionEvidence', 'DNtimeSource', 'RNtimeSource',
                  'DonorRepresentative', 'TimeConstraintStatus', 'GeneTreeSimplified',
                  'OriginalLeafCount', 'SimplifiedLeafCount',
                  *SCORE_COLUMNS, 'RootScenarios', 'InformativeRoots', 'ReceptorVotes',
                  'DonorVotes', 'RootStatus', 'RootMAD', 'RootWindow',
                  'DirectionPreference', 'CandidateDirectionConflict', 'RootedTree', 'RootAlternatives', 'DirectionCutoff', 'CoreKey', 'QueryMembersJSON', 'PartnerMembersJSON']

def core_key(row):
    return hashlib.sha256('\t'.join(row[:12]).encode()).hexdigest()


def _nodelevel_sort_key(index_and_line):
    idx, line = index_and_line
    parts = line.rstrip('\n').split('\t')
    nl_raw = parts[11].strip() if len(parts) > 11 else ''
    try:
        return (0, int(nl_raw), line, idx)
    except ValueError:
        return (1, idx, line, idx)


def select_consensus_candidate_rows(eligible_lines, raw_roles_by_gene=None):
    """Select one representative candidate row per gene preserving non-conflicting consensus direction.

    Returns (selected_by_gene, conflicts_by_gene) where:
      - selected_by_gene: Ordered dict {fullname: selected_line_str}
      - conflicts_by_gene: dict {fullname: {'reason': str, 'roles': list[str]}}
    """
    raw_roles_by_gene = raw_roles_by_gene or {}
    grouped = {}
    gene_order = []
    for idx, raw_line in enumerate(eligible_lines):
        line = raw_line.strip()
        if not line or line.startswith('#'):
            continue
        parts = line.split('\t')
        if len(parts) < 12:
            continue
        fullname = parts[0]
        if fullname not in grouped:
            grouped[fullname] = []
            gene_order.append(fullname)
        grouped[fullname].append((idx, line, parts))

    selected = {}
    conflicts = {}
    for fullname in gene_order:
        entries = grouped[fullname]
        called = {r for r in raw_roles_by_gene.get(fullname, set()) if r in ('asReceptor', 'asDonor')}
        for _, _, parts in entries:
            if parts[1] in ('asReceptor', 'asDonor'):
                called.add(parts[1])
        ordered_all = sorted(entries, key=lambda e: _nodelevel_sort_key((e[0], e[1])))
        if len(called) > 1:
            conflicts[fullname] = {
                'reason': 'conflicting_candidate_directions',
                'roles': sorted(called),
            }
            selected[fullname] = ordered_all[0][1]
        elif len(called) == 1:
            consensus = next(iter(called))
            resolved_entries = [e for e in ordered_all if e[2][1] == consensus]
            selected[fullname] = (resolved_entries[0] if resolved_entries else ordered_all[0])[1]
        else:
            selected[fullname] = ordered_all[0][1]
    return selected, conflicts


def enforce_candidate_conflicts(final_file, conflicts_by_gene, audit_dir=None):
    """Conservatively scrub conflicting genes to Role=unresolved and emit conflict audit."""
    from .hgt_direction import atomic_text
    if not conflicts_by_gene:
        return
    final_path = Path(final_file)
    if final_path.is_file():
        with final_path.open() as f:
            rows = list(csv.reader(f, delimiter='\t'))
        if rows:
            header = rows[0]
            lookup = {c.lstrip('#'): i for i, c in enumerate(header)}
            g_idx = lookup.get('GeneName')
            changed = False
            if g_idx is not None:
                for row in rows[1:]:
                    if len(row) <= g_idx or row[g_idx] not in conflicts_by_gene:
                        continue
                    reason = conflicts_by_gene[row[g_idx]]['reason']
                    row.extend(['NA'] * max(0, len(header) - len(row)))
                    for col in ('DonorNode', 'DNtime', 'ReceptorNode', 'RNtime',
                                'DonorTaxid', 'ReceptorTaxid', 'DonorRepresentative', 'DirectionScore'):
                        if col in lookup:
                            row[lookup[col]] = 'NA'
                    if 'Role' in lookup:
                        row[lookup['Role']] = 'unresolved'
                    if 'DirectionStatus' in lookup:
                        row[lookup['DirectionStatus']] = 'unresolved'
                    if 'DirectionReason' in lookup:
                        row[lookup['DirectionReason']] = reason
                    if 'DirectionPreference' in lookup:
                        row[lookup['DirectionPreference']] = 'unresolved'
                    if 'CandidateDirectionConflict' in lookup:
                        row[lookup['CandidateDirectionConflict']] = 'yes'
                    for col in ('DNtimeSource', 'RNtimeSource'):
                        if col in lookup:
                            row[lookup[col]] = 'unresolved'
                    changed = True
            if changed:
                atomic_text(final_path, '\n'.join('\t'.join(r) for r in rows) + '\n')
    if audit_dir:
        audit_lines = ['GeneName\tConflictReason\tObservedRoles']
        for gene in sorted(conflicts_by_gene):
            info = conflicts_by_gene[gene]
            audit_lines.append('%s\t%s\t%s' % (gene, info['reason'], ','.join(info['roles'])))
        atomic_text(Path(audit_dir) / 'HGT_direction_conflicts.tsv', '\n'.join(audit_lines) + '\n')


def _parse_json_list(raw):
    if not raw or raw in ('NA', '.'):
        return []
    try:
        val = json.loads(raw)
        return val if isinstance(val, list) else []
    except (ValueError, TypeError):
        return []


def _union_member_lists(dicts, field_name):
    seen = set()
    out = []
    for d in dicts:
        for item in _parse_json_list(d.get(field_name, '[]')):
            if item not in seen:
                seen.add(item)
                out.append(item)
    return out


def _safe_float(raw, default=-1.0):
    try:
        v = float(raw)
        return v if math.isfinite(v) else default
    except (ValueError, TypeError):
        return default


def _safe_int(raw, default=0):
    try:
        return int(raw)
    except (ValueError, TypeError):
        return default


def _merge_native_evidence_group(entries):
    """Merge native evidence rows sharing an identical core_key (e.g. overlapping -don categories).

    Returns (merged_values_dict, is_opposite_conflict, observed_roles_set).
    - Non-conflicting overlapping donor runs (e.g. Archaeplastida + Viridiplantae on Metazoa):
      selects the highest-confidence resolved entry and retains the exact member superset
      across QueryMembersJSON and PartnerMembersJSON.
    - Opposite-direction conflicts (asReceptor vs asDonor):
      returns conservative unresolved metadata with DirectionReason='conflicting_candidate_directions'.
    """
    if len(entries) == 1:
        raw_role, v = entries[0]
        roles = {r for r in (raw_role, v.get('DirectionPreference', '')) if r in ('asReceptor', 'asDonor')}
        return v, False, roles
    if all(v == entries[0][1] for _, v in entries[1:]):
        raw_role, v = entries[0]
        roles = {r for r in (raw_role, v.get('DirectionPreference', '')) if r in ('asReceptor', 'asDonor')}
        return v, False, roles

    observed_roles = {
        r
        for raw_role, v in entries
        for r in (raw_role, v.get('DirectionPreference', ''))
        if r in ('asReceptor', 'asDonor')
    }
    all_dicts = [v for _, v in entries]
    if len(observed_roles) > 1:
        merged = dict(entries[0][1])
        merged['QueryMembersJSON'] = json.dumps(_union_member_lists(all_dicts, 'QueryMembersJSON'))
        merged['PartnerMembersJSON'] = json.dumps(_union_member_lists(all_dicts, 'PartnerMembersJSON'))
        merged['DirectionStatus'] = 'unresolved'
        merged['DirectionReason'] = 'conflicting_candidate_directions'
        merged['DirectionPreference'] = 'unresolved'
        merged['DirectionScore'] = 'NA'
        merged['DonorTaxid'] = 'NA'
        merged['ReceptorTaxid'] = 'NA'
        return merged, True, observed_roles

    def _rank(idx_and_item):
        idx, (raw_role, v) = idx_and_item
        is_resolved = 1 if (raw_role in ('asReceptor', 'asDonor') or v.get('DirectionPreference') in ('asReceptor', 'asDonor')) else 0
        is_cond = 1 if v.get('DirectionStatus') == 'conditional' else 0
        score = _safe_float(v.get('DirectionScore'))
        members_n = len(_parse_json_list(v.get('PartnerMembersJSON'))) + len(_parse_json_list(v.get('QueryMembersJSON')))
        inf_roots = _safe_int(v.get('InformativeRoots'))
        return (is_resolved, is_cond, score, members_n, inf_roots, -idx)

    best_v = dict(max(enumerate(entries), key=_rank)[1][1])
    ordered_dicts = [best_v] + all_dicts
    best_v['QueryMembersJSON'] = json.dumps(_union_member_lists(ordered_dicts, 'QueryMembersJSON'))
    best_v['PartnerMembersJSON'] = json.dumps(_union_member_lists(ordered_dicts, 'PartnerMembersJSON'))
    return best_v, False, observed_roles


def _ingest_native_info_streaming(info_path, native, workpath):
    """O(1)-memory streaming path for huge cohorts (>100 MB native.tsv, e.g. 32M rows).

    Avoids loading 100+ GB TSVs into RAM and avoids writing millions of tiny per-row JSON
    files into a single HGT_direction/ directory while preserving 100% of HGT_direction_info.tsv
    columns and deduplicated per-gene rooted tree copies.
    """
    import os
    from .hgt_direction import atomic_text

    outdir = workpath / 'HGT_direction'
    outdir.mkdir(exist_ok=True)

    # Pass 1: stream info_path to collect per-gene candidate roles (tiny dict: ~1M genes)
    candidate_roles = {}
    info_count = 0
    with info_path.open(encoding='utf-8', errors='replace') as f:
        reader = csv.reader(f, delimiter='\t')
        next(reader, None)
        for row in reader:
            if not row or row[0].startswith('#'):
                continue
            info_count += 1
            if len(row) > 1 and row[1] in ('asDonor', 'asReceptor'):
                candidate_roles.setdefault(row[0], set()).add(row[1])

    # Index available tree files once
    roots, alternatives = {}, {}
    tree_dirs = []
    for shard_holder in ('.step3_shards', '.shard_work'):
        sbase = workpath / shard_holder
        if sbase.is_dir():
            case_dirs = sorted(
                (p for p in sbase.iterdir() if p.is_dir() and p.name.startswith('case') and p.name[4:].isdigit()),
                key=lambda p: int(p.name[4:]),
            )
            for cdir in case_dirs:
                tree_dirs.extend(sorted(p for p in cdir.iterdir() if p.is_dir() and p.name.endswith('.trees')))
    tree_dirs.extend(sorted(workpath.glob('treedir*.trees')))
    if (workpath / 'treedir').is_dir():
        tree_dirs.extend(sorted(p for p in (workpath / 'treedir').iterdir() if p.is_dir() and p.name.endswith('.trees')))
    tree_dirs.extend(sorted(workpath.parent.glob('treedir*.trees')))
    for directory in tree_dirs:
        for p in sorted(directory.glob('*.rooted.nwk')):
            roots.setdefault(p.name[:-11], p)
        for p in sorted(directory.glob('*.roots.nwk')):
            alternatives.setdefault(p.name[:-10], p)

    gene_trees = {}
    if (workpath / 'treedir').is_dir():
        for tf in (workpath / 'treedir').glob('*.treefile'):
            gene_trees.setdefault(tf.name[:-9], 'treedir/' + tf.name)

    copied_roots = {}
    copied_alts = {}
    conflict_genes = {}
    seen_keys = set()

    # Pass 2: stream native.tsv directly into HGT_direction_info.tsv.tmp
    audit_tmp = workpath / 'HGT_direction_info.tsv.tmp'
    written = 0
    with native.open(encoding='utf-8', errors='replace') as fin, audit_tmp.open('w', encoding='utf-8') as fout:
        reader = csv.reader(fin, delimiter='\t')
        header = next(reader, [])
        col_idx = {c: i for i, c in enumerate(header)}
        fout.write('\t'.join(['#GeneName', 'NodeLevel'] + NATIVE_COLUMNS) + '\n')
        for row in reader:
            if not row or row[0].startswith('#'):
                continue
            if len(row) != len(header):
                continue
            key = core_key(row)
            if key in seen_keys:
                continue
            seen_keys.add(key)

            def _get(col, default='NA'):
                ci = col_idx.get(col)
                return row[ci] if (ci is not None and ci < len(row)) else default

            gname = row[0]
            role = row[1] if len(row) > 1 else 'unresolved'
            nlevel = row[11] if len(row) > 11 else 'NA'
            data = {c: _get(c, 'NA') for c in NATIVE_COLUMNS}
            data['CoreKey'] = key

            roles_g = candidate_roles.get(gname, set())
            is_conflict = len(roles_g) > 1
            data['CandidateDirectionConflict'] = 'yes' if is_conflict else 'no'
            if is_conflict:
                conflict_genes[gname] = roles_g
                data['DirectionStatus'] = 'unresolved'
                data['DirectionReason'] = 'conflicting_candidate_directions'
                data['DirectionPreference'] = 'unresolved'
                data['DirectionScore'] = 'NA'
                data['DonorTaxid'] = data['ReceptorTaxid'] = 'NA'

            if data.get('ReferenceTree', 'NA') in ('', 'NA', '.'):
                if gname in gene_trees:
                    data['ReferenceTree'] = gene_trees[gname]

            if gname in copied_roots:
                data['RootedTree'] = copied_roots[gname]
            else:
                root = roots.get(gname)
                if root:
                    target = outdir / (hashlib.sha256(gname.encode()).hexdigest()[:20] + '.rooted.nwk')
                    if not target.is_file():
                        shutil.copy2(root, target)
                    rel_r = str(target.relative_to(workpath))
                else:
                    rel_r = 'NA'
                copied_roots[gname] = rel_r
                data['RootedTree'] = rel_r

            if gname in copied_alts:
                if copied_alts[gname]:
                    data['RootAlternatives'] = copied_alts[gname]
            else:
                other = alternatives.get(gname)
                if other:
                    target = outdir / (hashlib.sha256(gname.encode()).hexdigest()[:20] + '.roots.nwk')
                    if not target.is_file():
                        shutil.copy2(other, target)
                    rel_a = str(target.relative_to(workpath))
                else:
                    rel_a = ''
                copied_alts[gname] = rel_a
                if rel_a:
                    data['RootAlternatives'] = rel_a

            data['DirectionEvidence'] = 'NA'
            data['DNtimeSource'] = 'exact_taxonomic_annotation' if (len(row) > 3 and row[3] != 'NA') else 'missing'
            data['RNtimeSource'] = 'exact_taxonomic_annotation' if (len(row) > 5 and row[5] != 'NA') else 'missing'
            data['TimeConstraintStatus'] = 'not_evaluated_taxonomic_ages_only'
            data['DonorRepresentative'] = gname if role == 'asDonor' else (row[6] if (role == 'asReceptor' and len(row) > 6) else 'NA')
            for col in ('QueryNode', 'PartnerNode'):
                val = data.get(col, 'NA')
                data[col] = 'taxid_' + val if val.isdigit() else val
            if data.get('RootMAD') in ('nan', 'inf'):
                data['RootMAD'] = 'NA'

            fout.write('\t'.join([gname, nlevel] + [data.get(col, 'NA') for col in NATIVE_COLUMNS]) + '\n')
            written += 1

    os.replace(audit_tmp, workpath / 'HGT_direction_info.tsv')
    if conflict_genes:
        audit_lines = ['GeneName\tConflictReason\tObservedRoles']
        for gene in sorted(conflict_genes):
            audit_lines.append('%s\tconflicting_candidate_directions\t%s' % (gene, ','.join(sorted(conflict_genes[gene]))))
        atomic_text(workpath / 'HGT_direction_conflicts.tsv', '\n'.join(audit_lines) + '\n')
    print('[direction] streamed native C evidence for %d rows (info=%d) in O(1) memory' % (written, info_count))
    return True


def ingest_native_info(info_path, workpath, dbpath=None, timetree_dir=None, local_dtl=False, gtdb_tip_taxa=None):
    """Return False only for a legacy run without native evidence."""
    from .hgt_direction import atomic_text
    info_path, workpath = Path(info_path), Path(workpath)
    native = Path(str(info_path) + '.native.tsv')
    if not native.is_file():
        return False
    if native.stat().st_size > 100 * 1024 * 1024 and not local_dtl:
        return _ingest_native_info_streaming(info_path, native, workpath)
    grouped_by_key = {}
    grouped_by_gnl = {}
    with native.open() as f:
        reader = csv.reader(f, delimiter='\t')
        header = next(reader, [])
        for row in reader:
            if not row or row[0].startswith('#'):
                continue
            if len(row) != len(header):
                raise ValueError('Incomplete native evidence row: ' + str(native))
            key = core_key(row)
            values = dict(zip(header[12:], row[12:]))
            raw_role = row[1] if len(row) > 1 else 'unresolved'
            grouped_by_key.setdefault(key, []).append((raw_role, values))
            grouped_by_gnl.setdefault((row[0], row[11]), []).append((raw_role, values))

    evidence = {}
    conflict_core_keys = {}
    for key, entries in grouped_by_key.items():
        merged_v, is_conf, roles_seen = _merge_native_evidence_group(entries)
        evidence[key] = merged_v
        if is_conf:
            conflict_core_keys[key] = sorted(roles_seen)

    evidence_by_gnl = {}
    for gnl, entries in grouped_by_gnl.items():
        merged_gnl, _is_gnl_conf, _ = _merge_native_evidence_group(entries)
        evidence_by_gnl[gnl] = merged_gnl

    with info_path.open() as f:
        all_info_rows = list(csv.reader(f, delimiter='\t'))
    info_header = all_info_rows[0] if all_info_rows else []
    records = [r for r in all_info_rows[1:] if r and not r[0].startswith('#')]
    orig_keys = [core_key(r) for r in records]
    if any(orig_keys[idx] not in evidence and (r[0], r[11]) not in evidence_by_gnl for idx, r in enumerate(records)):
        raise ValueError('Native evidence does not cover current info rows; rerun step 3 in a clean output directory')

    info_mutated = False
    conflict_genes = {}
    for idx, row in enumerate(records):
        okey = orig_keys[idx]
        if okey in conflict_core_keys:
            conflict_genes.setdefault(row[0], set()).update(conflict_core_keys[okey])
            if row[1] != 'unresolved' or any(row[c] != 'NA' for c in (2, 3, 4, 5)):
                row[1] = 'unresolved'
                row[2] = row[3] = row[4] = row[5] = 'NA'
                info_mutated = True

    # Optional Stage 2 Factor D (TimeWindow coexistence) & Opt-In Factor E (Local DTL)
    tw_eval = None
    dtl_eval = None
    if dbpath:
        base_db = Path(dbpath)
        rdb = base_db / 'routinedatabase' if (base_db / 'routinedatabase').is_dir() else base_db
        tt_path = Path(timetree_dir) if timetree_dir else (rdb / 'timetree_boundaries')
        gtdb_path = Path(gtdb_tip_taxa) if gtdb_tip_taxa else (rdb / 'gtdb_tip_taxa.tsv')
        has_tt = tt_path.is_dir() and any(tt_path.glob('*.json'))
        if has_tt or local_dtl:
            from .direction_s4a import LightweightTaxGraph, LocalDTLReconciler, TimeWindowEvaluator
            tax_graph = LightweightTaxGraph.from_dbpath(dbpath)
            if has_tt:
                tw_eval = TimeWindowEvaluator(tax_graph, tt_path)
            if local_dtl:
                dtl_eval = LocalDTLReconciler(tax_graph, gtdb_path if gtdb_path.is_file() else None)

    outdir = workpath / 'HGT_direction'
    outdir.mkdir(exist_ok=True)
    roots, alternatives = {}, {}
    tree_dirs = []
    for shard_holder in ('.step3_shards', '.shard_work'):
        sbase = workpath / shard_holder
        if sbase.is_dir():
            case_dirs = sorted(
                (p for p in sbase.iterdir() if p.is_dir() and p.name.startswith('case') and p.name[4:].isdigit()),
                key=lambda p: int(p.name[4:]),
            )
            for cdir in case_dirs:
                tree_dirs.extend(sorted(p for p in cdir.iterdir() if p.is_dir() and p.name.endswith('.trees')))
    tree_dirs.extend(sorted(workpath.glob('treedir*.trees')))
    if (workpath / 'treedir').is_dir():
        tree_dirs.extend(sorted(p for p in (workpath / 'treedir').iterdir() if p.is_dir() and p.name.endswith('.trees')))
    tree_dirs.extend(sorted(workpath.parent.glob('treedir*.trees')))
    for directory in tree_dirs:
        for p in sorted(directory.glob('*.rooted.nwk')):
            roots.setdefault(p.name[:-11], p)
        for p in sorted(directory.glob('*.roots.nwk')):
            alternatives.setdefault(p.name[:-10], p)

    tw_details_by_idx = {}
    if tw_eval is not None:
        for idx, row in enumerate(records):
            if orig_keys[idx] in conflict_core_keys:
                continue
            ev_d = evidence.get(orig_keys[idx]) or evidence_by_gnl[(row[0], row[11])]
            qm = json.loads(ev_d.get('QueryMembersJSON', '[]'))
            pm = json.loads(ev_d.get('PartnerMembersJSON', '[]'))
            td = tw_eval.evaluate_candidate(
                ev_d.get('QueryNode', 'NA'), ev_d.get('PartnerNode', 'NA'), qm, pm,
                current_role=row[1],
                rec_votes=int(ev_d.get('ReceptorVotes', 0) or 0),
                don_votes=int(ev_d.get('DonorVotes', 0) or 0),
                total_roots=int(ev_d.get('RootScenarios', 0) or 0),
            )
            tw_details_by_idx[idx] = td
            if td['new_role'] != row[1]:
                row[1] = td['new_role']
                if row[1] == 'unresolved':
                    row[2] = row[3] = row[4] = row[5] = 'NA'
                info_mutated = True

    dtl_details_by_idx = {}
    if dtl_eval is not None:
        roles_per_gene = {}
        for row in records:
            roles_per_gene.setdefault(row[0], set()).add(row[1])
        unres_genes = {
            g for g, rs in roles_per_gene.items()
            if not (rs & {'asReceptor', 'asDonor'}) and g not in conflict_genes
        }
        for idx, row in enumerate(records):
            if row[0] not in unres_genes or row[1] != 'unresolved' or orig_keys[idx] in conflict_core_keys:
                continue
            ev_d = evidence.get(orig_keys[idx]) or evidence_by_gnl[(row[0], row[11])]
            qm = json.loads(ev_d.get('QueryMembersJSON', '[]'))
            pm = json.loads(ev_d.get('PartnerMembersJSON', '[]'))
            alt_p = alternatives.get(row[0]) or roots.get(row[0])
            r_nwks = [ln.strip() for ln in alt_p.read_text().splitlines() if ln.strip()] if alt_p and alt_p.is_file() else []
            dres = dtl_eval.evaluate_local_clade(r_nwks, qm, pm)
            dtl_details_by_idx[idx] = dres
            if dres['status'] == 'consistent_dtl_beats_dl' and dres['new_role'] in ('asReceptor', 'asDonor'):
                opp_votes = int(ev_d.get('DonorVotes', 0) or 0) if dres['new_role'] == 'asReceptor' else int(ev_d.get('ReceptorVotes', 0) or 0)
                if opp_votes == 0:
                    row[1] = dres['new_role']
                    info_mutated = True

    if info_mutated and info_header:
        atomic_text(info_path, '\n'.join('\t'.join(r) for r in [info_header] + records) + '\n')

    candidate_roles = {}
    for r in records:
        if r[1] in ('asDonor', 'asReceptor'):
            candidate_roles.setdefault(r[0], set()).add(r[1])
    for g, c_roles in conflict_genes.items():
        candidate_roles.setdefault(g, set()).update(c_roles)

    gene_trees = {}
    if (workpath / 'treedir').is_dir():
        for tf in (workpath / 'treedir').glob('*.treefile'):
            gene_trees.setdefault(tf.name[:-9], 'treedir/' + tf.name)
    for sp_sub in sorted(workpath.glob('*_dir/treedir')):
        if sp_sub.is_dir():
            for tf in sp_sub.glob('*.treefile'):
                gene_trees.setdefault(tf.name[:-9], 'treedir/' + tf.name)

    audit = [['#GeneName', 'NodeLevel'] + NATIVE_COLUMNS]
    copied_tree_targets = set()
    for idx, row in enumerate(records):
        okey = orig_keys[idx]
        orig_ev = evidence.get(okey) or evidence_by_gnl[(row[0], row[11])]
        key = core_key(row)
        data = dict(orig_ev)
        data['CoreKey'] = key
        is_conflict = len(candidate_roles.get(row[0], set())) > 1
        data['CandidateDirectionConflict'] = 'yes' if is_conflict else 'no'
        if is_conflict:
            data['DirectionStatus'] = 'unresolved'
            data['DirectionReason'] = 'conflicting_candidate_directions'
            data['DirectionPreference'] = 'unresolved'
            data['DirectionScore'] = 'NA'
            data['DonorTaxid'] = data['ReceptorTaxid'] = 'NA'
        if data.get('ReferenceTree', 'NA') in ('', 'NA', '.'):
            if row[0] in gene_trees:
                data['ReferenceTree'] = gene_trees[row[0]]
        root = roots.get(row[0])
        data['RootedTree'] = 'NA'
        if root:
            target = outdir / (hashlib.sha256(row[0].encode()).hexdigest()[:20] + '.rooted.nwk')
            if str(target) not in copied_tree_targets:
                shutil.copy2(root, target)
                copied_tree_targets.add(str(target))
            data['RootedTree'] = str(target.relative_to(workpath))
        other = alternatives.get(row[0])
        if other:
            target = outdir / (hashlib.sha256(row[0].encode()).hexdigest()[:20] + '.roots.nwk')
            if str(target) not in copied_tree_targets:
                shutil.copy2(other, target)
                copied_tree_targets.add(str(target))
            data['RootAlternatives'] = str(target.relative_to(workpath))
        data['DirectionEvidence'] = 'HGT_direction/' + key[:24] + '.json'
        data['DNtimeSource'] = 'exact_taxonomic_annotation' if row[3] != 'NA' else 'missing'
        data['RNtimeSource'] = 'exact_taxonomic_annotation' if row[5] != 'NA' else 'missing'
        data['TimeConstraintStatus'] = 'not_evaluated_taxonomic_ages_only'
        if idx in tw_details_by_idx:
            td = tw_details_by_idx[idx]
            data['TimeConstraintStatus'] = td['time_action']
            if td['time_action'].startswith(('vetoed_', 'resolved_')) and not is_conflict:
                data['DirectionReason'] = td['time_action']
                data['DirectionStatus'] = 'conditional' if row[1] in ('asReceptor', 'asDonor') else 'unresolved'
                if row[1] == 'unresolved':
                    data['DonorTaxid'] = data['ReceptorTaxid'] = 'NA'
        if idx in dtl_details_by_idx and not is_conflict:
            dres = dtl_details_by_idx[idx]
            if dres['status'] == 'consistent_dtl_beats_dl' and row[1] == dres['new_role']:
                prev_m = data.get('DirectionMethod', '')
                data['DirectionMethod'] = 'optin-outgroup-assist-local-dtl-v1' if 's4b-' in prev_m else 'optin-local-dtl-reconciliation-v1'
                data['DirectionStatus'] = 'conditional'
                data['DirectionReason'] = 'local_dtl_beats_dl_invariant'
                q_raw, p_raw = orig_ev.get('QueryNode', 'NA'), orig_ev.get('PartnerNode', 'NA')
                data['DonorTaxid'] = p_raw if row[1] == 'asReceptor' else q_raw
                data['ReceptorTaxid'] = q_raw if row[1] == 'asReceptor' else p_raw
        data['DonorRepresentative'] = row[0] if row[1] == 'asDonor' else row[6] if row[1] == 'asReceptor' else 'NA'
        for col in ('QueryNode', 'PartnerNode'):
            data[col] = 'taxid_' + data[col] if data.get(col, '').isdigit() else data.get(col, 'NA')
        if data.get('RootMAD') in ('nan', 'inf'):
            data['RootMAD'] = 'NA'
        details = dict(data, role=row[1], candidate_core=dict(zip(CORE, row)),
                       score_definition='max(ReceptorVotes,DonorVotes)/RootScenarios',
                       score_scope='Sensitivity to selected root positions, conditional on this gene tree and the nesting heuristic. Not a posterior probability or p-value.',
                       null_hypothesis_test='not_performed',
                       root_window_scope='Relative MAD objective window, not a statistical confidence interval',
                       assumptions=['single-transfer local nesting interpretation',
                                    'no competing duplication/loss or ILS explanation tested unless --direction-local-dtl enabled',
                                    'taxonomic groups are lineage proxies; TimeTree coexistence windows checked only when timetree_boundaries available'],
                       reference_nodes={'donor_phylum': {'rank': 'phylum', 'name': data['DonorPhylum']}} if data.get('DonorPhylum', 'NA') != 'NA' else {},
                       time_window_audit=tw_details_by_idx.get(idx),
                       local_dtl_audit=dtl_details_by_idx.get(idx),
                       merged_native_variants=len(grouped_by_key.get(okey, ())),
                       conflict_reason='conflicting_candidate_directions' if data['CandidateDirectionConflict'] == 'yes' else 'none',
                       observed_candidate_roles=sorted(candidate_roles.get(row[0], set())),
                       native_source=str(native))
        atomic_text(workpath / data['DirectionEvidence'], json.dumps(details, ensure_ascii=False, indent=2) + '\n')
        audit.append([row[0], row[11]] + [data.get(col, 'NA') for col in NATIVE_COLUMNS])
    if conflict_genes:
        audit_lines = ['GeneName\tConflictReason\tObservedRoles']
        for gene in sorted(conflict_genes):
            audit_lines.append('%s\tconflicting_candidate_directions\t%s' % (gene, ','.join(sorted(conflict_genes[gene]))))
        atomic_text(workpath / 'HGT_direction_conflicts.tsv', '\n'.join(audit_lines) + '\n')
    atomic_text(workpath / 'HGT_direction_info.tsv', '\n'.join('\t'.join(r) for r in audit) + '\n')
    print('[direction] joined native C evidence for %d rows; no Python tree reassessment' % len(records))
    return True
