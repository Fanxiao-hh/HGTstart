"""Stage 2 Direction Evidence Engine (`dev19.7-direction-s4a`):
  - Production Default (`S4a`): Factor D (`TimeWindowEvaluator`) TimeTree5 HTTP-200
    semantic-error audit, separate crown/stem provenance fields, and bidirectional
    coexistence time-window violation exclusion (both feasible -> retain unresolved).
  - Opt-In Candidate Feature (`--direction-local-dtl`): Factor E (`LocalDTLReconciler`)
    exact Bansal-Alm-Kellogg local `DL` vs `DTL` dynamic programming across rooted
    gene-tree scenarios and species-tree refinements (`ncbi_left`, `ncbi_right`, and
    optional `gtdb_r232_hybrid`).
"""
from __future__ import annotations

import collections
import gzip
import json
import math
from pathlib import Path
import re

from .hgt_direction import parse_tree

LUCA_UPPER_MYA = 4280.0


def _pos_float(val):
    if val in (None, '', 'NA', 'null'):
        return None
    try:
        x = float(val)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) and x > 0 else None


def parse_timetree_boundary(payload: dict, expected_taxid: str | int | None = None) -> dict:
    """Audit a TimeTree HTTP response, separating readable ages from HTTP-200 semantic errors."""
    exp = str(expected_taxid) if expected_taxid is not None else str(payload.get('taxid', ''))
    http_status = payload.get('status', payload.get('http_status', 200))
    resp = payload.get('response')
    if http_status != 200 or not isinstance(resp, dict):
        return {'taxid': exp, 'status': 'unavailable', 'missing_reason': f'http_{http_status}'}
    if resp.get('error'):
        return {'taxid': exp, 'status': 'unavailable', 'missing_reason': f"semantic_error:{resp.get('error')}"}
    obs_tid = str(resp.get('taxon_id', exp))
    found = {str(x) for x in resp.get('found_ids', [exp])} if 'found_ids' in resp else {exp}
    if (exp and obs_tid and obs_tid != exp) or (exp and found != {exp}) or resp.get('missing_ids'):
        return {'taxid': exp, 'status': 'unavailable', 'missing_reason': 'boundary_identity_mismatch_or_missing'}

    adj = _pos_float(resp.get('adjusted_age'))
    pre = _pos_float(resp.get('precomputed_age'))
    studies = [_pos_float(x.get('age_estimate')) for x in resp.get('study_data', []) if isinstance(x, dict)]
    studies = [x for x in studies if x is not None]
    nominal_field = 'adjusted_age' if adj is not None else ('precomputed_age' if pre is not None else None)
    nominal = adj if adj is not None else pre
    if nominal is None:
        return {'taxid': exp, 'status': 'unavailable', 'missing_reason': 'no_positive_nominal_age'}

    vals = studies + [nominal]
    if pre is not None:
        vals.append(pre)
    ci_lo = _pos_float(resp.get('precomputed_ci_low', resp.get('ci_low')))
    ci_hi = _pos_float(resp.get('precomputed_ci_high', resp.get('ci_high')))
    if ci_lo is not None and ci_hi is not None and ci_lo <= ci_hi:
        vals.extend([ci_lo, ci_hi])
    has_spread = len(set(vals)) > 1
    return {
        'taxid': exp,
        'status': 'exact_boundary_age_for_review',
        'nominal_field': nominal_field,
        'nominal_age_mya': nominal,
        'sensitivity_min_mya': min(vals),
        'sensitivity_max_mya': max(vals),
        'uncertainty_status': 'study_spread_available' if has_spread else 'single_age_uncertainty_unknown',
        'missing_reason': 'none' if has_spread else 'single_age_uncertainty_unknown',
    }


class LightweightTaxGraph:
    """Self-contained nodes.dmp/merged.dmp reader that avoids global Taxonomy.load side effects."""
    def __init__(self, tax_dir: Path):
        self.parent = {}
        self.rank = {}
        self.canon = {}
        merged = tax_dir / 'merged.dmp'
        if merged.is_file():
            with merged.open() as f:
                for ln in f:
                    p = [x.strip() for x in ln.split('|')]
                    if len(p) >= 2 and p[0]:
                        self.canon[p[0]] = p[1]
        nodes = tax_dir / 'nodes.dmp'
        if nodes.is_file():
            with nodes.open() as f:
                for ln in f:
                    p = [x.strip() for x in ln.split('|')]
                    if len(p) >= 3 and p[0]:
                        self.parent[p[0]] = p[1]
                        self.rank[p[0]] = p[2]

    @classmethod
    def from_dbpath(cls, dbpath: str | Path) -> 'LightweightTaxGraph':
        base = Path(dbpath)
        if (base / 'routinedatabase').is_dir():
            base = base / 'routinedatabase'
        td = base / 'taxdump'
        if not td.is_dir():
            td = base / 'taxonomy'
        return cls(td)

    def canonical(self, tid: str) -> str:
        cur = str(tid).removeprefix('taxid_')
        for _ in range(32):
            nxt = self.canon.get(cur)
            if nxt and nxt != cur:
                cur = nxt
            else:
                break
        return cur

    def ancestor_chain(self, tid: str) -> list[str]:
        cur = self.canonical(tid)
        out, seen = [], set()
        for _ in range(128):
            if not cur or cur in seen or cur not in self.parent:
                break
            seen.add(cur)
            out.append(cur)
            if cur == '1':
                break
            nxt = self.canonical(self.parent[cur])
            if nxt == cur:
                break
            cur = nxt
        return out

    def species_taxid(self, tid: str) -> str:
        for anc in self.ancestor_chain(tid):
            if self.rank.get(anc) == 'species':
                return anc
        return self.canonical(tid)

    def domain_of(self, tid: str) -> str:
        ch = set(self.ancestor_chain(tid))
        if '2' in ch:
            return 'Bacteria'
        if '2157' in ch:
            return 'Archaea'
        if '2759' in ch:
            return 'Eukaryota'
        if '10239' in ch:
            return 'Viruses'
        return 'Other'


class TimeWindowEvaluator:
    """Factor D: Bidirectional donor-recipient coexistence window evaluation & structured provenance."""
    def __init__(self, tax_graph: LightweightTaxGraph, timetree_dir: Path | None = None):
        self.tax = tax_graph
        self.tt_ages = {}
        self.raw_audit = collections.Counter()
        if timetree_dir and Path(timetree_dir).is_dir():
            for jf in sorted(Path(timetree_dir).glob('*.json')):
                try:
                    raw = json.loads(jf.read_text())
                except (OSError, ValueError):
                    continue
                parsed = parse_timetree_boundary(raw, jf.stem)
                self.tt_ages[jf.stem] = parsed
                self.raw_audit[f"{parsed['status']}::{parsed['missing_reason']}"] += 1

    def resolve_side_bounds(self, exact_lca: str, member_labels: list[str], is_monophyletic_fg: bool = True) -> dict:
        lca = self.tax.canonical(exact_lca)
        chain = self.tax.ancestor_chain(lca)
        dom = self.tax.domain_of(lca)

        sp_set = set()
        for lbl in member_labels:
            m = re.search(r'@@(\d+)$', lbl)
            if m:
                sp_set.add(self.tax.species_taxid(m.group(1)))
        n_species = len(sp_set)

        if n_species <= 1:
            crown_node, crown_steps, crown_source = lca, 0, 'extant_single_species'
            crown_min, crown_max = 0.0, 0.0
            crown_missing = 'single_species_no_crown_split'
        else:
            tt0 = self.tt_ages.get(lca)
            if tt0 and tt0['status'] == 'exact_boundary_age_for_review':
                crown_node, crown_steps = lca, 0
                crown_source = f"TimeTree5_{tt0['nominal_field']}"
                crown_min = float(tt0['sensitivity_min_mya'])
                crown_max = float(tt0['sensitivity_max_mya'])
                crown_missing = tt0['missing_reason']
            else:
                crown_min, crown_max = 0.0, None
                crown_node, crown_steps, crown_source = 'NA', -1, 'unavailable'
                crown_missing = tt0['missing_reason'] if tt0 else 'not_in_timetree_cache'
                for step_i, anc in enumerate(chain[1:], start=1):
                    tta = self.tt_ages.get(anc)
                    if tta and tta['status'] == 'exact_boundary_age_for_review':
                        crown_node, crown_steps = anc, step_i
                        crown_source = f"TimeTree5_ancestor_upper_bound({anc})"
                        crown_max = float(tta['sensitivity_max_mya'])
                        break

        stem_node, stem_steps = 'NA', -1
        stem_source, origin_max = 'LUCA_physical_upper_bound', LUCA_UPPER_MYA
        stem_missing = 'backtracked_to_cellular_root'
        for step_i, anc in enumerate(chain[1:], start=1):
            tta = self.tt_ages.get(anc)
            if tta and tta['status'] == 'exact_boundary_age_for_review':
                stem_node, stem_steps = anc, step_i
                stem_source = f"TimeTree5_stem_ancestor({anc})"
                origin_max = float(tta['sensitivity_max_mya'])
                stem_missing = 'none'
                break

        tt_exact = self.tt_ages.get(lca)
        enforce_entry_min = (
            dom == 'Eukaryota'
            and n_species >= 2
            and is_monophyletic_fg
            and tt_exact is not None
            and tt_exact['status'] == 'exact_boundary_age_for_review'
            and tt_exact['uncertainty_status'] == 'study_spread_available'
        )
        entry_min_mya = crown_min if enforce_entry_min else 0.0

        return {
            'exact_member_lca': lca,
            'domain': dom,
            'unique_species': n_species,
            'dated_crown_node': crown_node,
            'crown_backtrack_steps': crown_steps,
            'crown_source': crown_source,
            'crown_age_range_mya': [crown_min, crown_max],
            'crown_missing_reason': crown_missing,
            'dated_stem_node': stem_node,
            'stem_backtrack_steps': stem_steps,
            'stem_source': stem_source,
            'origin_upper_bound_mya': origin_max,
            'stem_missing_reason': stem_missing,
            'recipient_entry_min_mya': entry_min_mya,
        }

    def evaluate_candidate(self, query_node: str, partner_node: str,
                           q_members: list[str], p_members: list[str],
                           current_role: str, rec_votes: int = 0, don_votes: int = 0, total_roots: int = 0) -> dict:
        qb = self.resolve_side_bounds(query_node, q_members, is_monophyletic_fg=True)
        pb = self.resolve_side_bounds(partner_node, p_members, is_monophyletic_fg=True)

        p_to_q_min, p_to_q_max = qb['recipient_entry_min_mya'], pb['origin_upper_bound_mya']
        p_to_q_ok = p_to_q_max >= p_to_q_min

        q_to_p_min, q_to_p_max = pb['recipient_entry_min_mya'], qb['origin_upper_bound_mya']
        q_to_p_ok = q_to_p_max >= q_to_p_min

        new_role = current_role
        action = 'unchanged_both_feasible' if (p_to_q_ok and q_to_p_ok) else 'unchanged'
        if current_role == 'asReceptor' and not p_to_q_ok:
            new_role = 'unresolved'
            action = 'vetoed_asReceptor_young_donor_violates_recipient_crown'
        elif current_role == 'asDonor' and not q_to_p_ok:
            new_role = 'unresolved'
            action = 'vetoed_asDonor_young_donor_violates_recipient_crown'
        elif current_role == 'unresolved':
            if total_roots > 0 and rec_votes > 0 and don_votes > 0 and (rec_votes + don_votes == total_roots):
                if p_to_q_ok and not q_to_p_ok:
                    new_role = 'asReceptor'
                    action = 'resolved_asReceptor_opposite_violates_time_window'
                elif q_to_p_ok and not p_to_q_ok:
                    new_role = 'asDonor'
                    action = 'resolved_asDonor_opposite_violates_time_window'

        return {
            'new_role': new_role,
            'time_action': action,
            'p_to_q_window_mya': [p_to_q_min, p_to_q_max] if p_to_q_ok else None,
            'q_to_p_window_mya': [q_to_p_min, q_to_p_max] if q_to_p_ok else None,
            'p_to_q_feasible': p_to_q_ok,
            'q_to_p_feasible': q_to_p_ok,
            'query_bounds': qb,
            'partner_bounds': pb,
        }


def binarize_tree(children_map: dict[int, list[int]], root: int, reverse_order: bool = False) -> tuple[dict[int, list[int]], int]:
    new_ch = {}
    next_id = max(children_map.keys(), default=root) + 1

    def rec(u: int) -> int:
        nonlocal next_id
        ch = list(children_map.get(u, []))
        if not ch:
            new_ch[u] = []
            return u
        if reverse_order:
            ch = list(reversed(ch))
        b_ch = [rec(c) for c in ch]
        while len(b_ch) > 2:
            a = b_ch.pop(0)
            b = b_ch.pop(0)
            nid = next_id
            next_id += 1
            new_ch[nid] = [a, b]
            b_ch.insert(0, nid)
        new_ch[u] = b_ch
        return u

    rec(root)
    return new_ch, root


def exact_dl_vs_dtl_reconcile(
    g_children: dict[int, list[int]],
    g_root: int,
    g_leaf_species: dict[int, str],
    s_children: dict[int, list[int]],
    s_root: int,
    s_leaf_name: dict[int, str],
    q_species: set[str],
    p_species: set[str],
    dup_cost: float = 2.0,
    transfer_cost: float = 3.0,
    loss_cost: float = 1.0,
) -> dict:
    """Exact O(|G|*|S|) Bansal-Alm-Kellogg undated DL and DTL dynamic programming."""
    s_post, s_par = [], {s_root: None}
    stk = [s_root]
    while stk:
        u = stk.pop()
        s_post.append(u)
        for c in s_children.get(u, []):
            s_par[c] = u
            stk.append(c)
    s_post.reverse()

    s_desc, s_species_desc, name_to_sleaf = {}, {}, {}
    for s in s_post:
        ch = s_children.get(s, [])
        if not ch:
            s_desc[s] = {s}
            sp = s_leaf_name[s]
            s_species_desc[s] = {sp}
            name_to_sleaf[sp] = s
        else:
            s_desc[s] = {s} | set().union(*(s_desc[c] for c in ch))
            s_species_desc[s] = set().union(*(s_species_desc[c] for c in ch))

    incomparable = {}
    for s in s_post:
        anc_s, cur = set(), s
        while cur is not None:
            anc_s.add(cur)
            cur = s_par[cur]
        comp = anc_s | s_desc[s]
        incomparable[s] = [x for x in s_post if x not in comp]

    s_side = {}
    for s in s_post:
        sps = s_species_desc[s]
        in_q, in_p = bool(sps & q_species), bool(sps & p_species)
        s_side[s] = 'Q' if (in_q and not in_p) else ('P' if (in_p and not in_q) else 'M')

    g_post, stk = [], [g_root]
    while stk:
        u = stk.pop()
        g_post.append(u)
        for c in g_children.get(u, []):
            stk.append(c)
    g_post.reverse()

    INF = 1e18

    def solve(allow_transfer: bool):
        dp = {}
        for g in g_post:
            g_ch = g_children.get(g, [])
            cur = {}
            if not g_ch:
                s_leaf = name_to_sleaf[g_leaf_species[g]]
                for s in s_post:
                    cur[s] = (0.0, ('leaf',)) if s == s_leaf else (INF, None)
            else:
                g1, g2 = g_ch[0], g_ch[1]
                d1, d2 = dp[g1], dp[g2]
                for s in s_post:
                    s_ch = s_children.get(s, [])
                    best_cost, best_ev = d1[s][0] + d2[s][0] + dup_cost, ('D', s, (g1, s), (g2, s))
                    if len(s_ch) == 2:
                        sl, sr = s_ch[0], s_ch[1]
                        for ca, cb in [
                            (d1[sl][0] + d2[sr][0], ('S', s, (g1, sl), (g2, sr))),
                            (d1[sr][0] + d2[sl][0], ('S', s, (g1, sr), (g2, sl))),
                        ]:
                            if ca < best_cost:
                                best_cost, best_ev = ca, cb
                    if allow_transfer and incomparable[s]:
                        if d1[s][0] < INF:
                            best_t2 = min(incomparable[s], key=lambda t: d2[t][0])
                            ct = d1[s][0] + d2[best_t2][0] + transfer_cost
                            if ct < best_cost:
                                best_cost, best_ev = ct, ('T', s, best_t2, (g1, s), (g2, best_t2))
                        if d2[s][0] < INF:
                            best_t1 = min(incomparable[s], key=lambda t: d1[t][0])
                            ct = d2[s][0] + d1[best_t1][0] + transfer_cost
                            if ct < best_cost:
                                best_cost, best_ev = ct, ('T', s, best_t1, (g2, s), (g1, best_t1))
                    if len(s_ch) == 2:
                        sl, sr = s_ch[0], s_ch[1]
                        if cur[sl][0] + loss_cost < best_cost:
                            best_cost, best_ev = cur[sl][0] + loss_cost, ('L', s, (g, sl))
                        if cur[sr][0] + loss_cost < best_cost:
                            best_cost, best_ev = cur[sr][0] + loss_cost, ('L', s, (g, sr))
                    cur[s] = (best_cost, best_ev)
            dp[g] = cur

        opt_cost = min(dp[g_root][s][0] for s in s_post)
        tied_roots = [s for s in s_post if abs(dp[g_root][s][0] - opt_cost) <= 1e-9]
        all_dirs = set()
        for rs in tied_roots:
            trs, stk_t = [], [(g_root, rs)]
            while stk_t:
                gu, su = stk_t.pop()
                ev = dp[gu][su][1]
                if not ev or ev[0] == 'leaf':
                    continue
                if ev[0] == 'L':
                    stk_t.append(ev[2])
                elif ev[0] in ('D', 'S'):
                    stk_t.extend([ev[2], ev[3]])
                elif ev[0] == 'T':
                    trs.append((s_side[ev[1]], s_side[ev[2]]))
                    stk_t.extend([ev[3], ev[4]])
            p2q = sum(1 for a, b in trs if a == 'P' and b == 'Q')
            q2p = sum(1 for a, b in trs if a == 'Q' and b == 'P')
            if p2q > 0 and q2p == 0:
                all_dirs.add('asReceptor')
            elif q2p > 0 and p2q == 0:
                all_dirs.add('asDonor')
            else:
                all_dirs.add('ambiguous')
        return opt_cost, all_dirs

    dl_cost, _ = solve(False)
    dtl_cost, dtl_dirs = solve(True)
    net_dir = next(iter(dtl_dirs)) if len(dtl_dirs) == 1 and 'ambiguous' not in dtl_dirs else 'unresolved'
    return {
        'dl_cost': dl_cost,
        'dtl_cost': dtl_cost,
        'delta_dl_minus_dtl': dl_cost - dtl_cost,
        'dtl_direction': net_dir,
    }


class LocalDTLReconciler:
    """Opt-in Factor E local species-tree / gene-tree DTL reconciliation (`--direction-local-dtl`)."""
    def __init__(self, tax_graph: LightweightTaxGraph, gtdb_tip_taxa_tsv: Path | None = None):
        self.tax = tax_graph
        self.tip_override = {}
        if gtdb_tip_taxa_tsv and Path(gtdb_tip_taxa_tsv).is_file():
            with Path(gtdb_tip_taxa_tsv).open() as f:
                for ln in f:
                    ln = ln.strip()
                    if ln and not ln.startswith('#') and '\t' in ln:
                        k, v = ln.split('\t', 1)
                        if k and v:
                            self.tip_override[k] = v

    def species_id_of_tip(self, tip_lbl: str) -> str | None:
        if tip_lbl in self.tip_override:
            return f"GTDB::{self.tip_override[tip_lbl]}"
        m = re.search(r'@@(\d+)$', tip_lbl)
        if not m:
            return None
        chain = self.tax.ancestor_chain(m.group(1))
        for anc in chain:
            if self.tax.rank.get(anc) == 'species':
                return f"NCBI::{anc}"
        return f"NCBI::{chain[0]}" if chain else None

    def build_species_refinements(self, sp_to_tid: dict[str, str]) -> list[tuple[str, dict[int, list[int]], int, dict[int, str]]]:
        edges = collections.defaultdict(set)
        sp_node_id, tid_to_int = {}, {}
        next_int = 1

        def get_tnode(t_str: str) -> int:
            nonlocal next_int
            if t_str not in tid_to_int:
                tid_to_int[t_str] = next_int
                next_int += 1
            return tid_to_int[t_str]

        root_tid = '1'
        for sp_key, raw_tid in sorted(sp_to_tid.items()):
            chain = self.tax.ancestor_chain(raw_tid) or [raw_tid, '1']
            leaf_id = next_int
            next_int += 1
            sp_node_id[leaf_id] = sp_key
            prev = leaf_id
            for anc in chain:
                u = get_tnode(anc)
                edges[u].add(prev)
                prev = u
                root_tid = anc

        raw_root = get_tnode('1') if '1' in tid_to_int else get_tnode(root_tid)
        ch_multi, s_leaf_name = {}, {}

        def comp(u: int) -> int:
            if u in sp_node_id:
                ch_multi[u] = []
                s_leaf_name[u] = sp_node_id[u]
                return u
            kids = sorted(edges.get(u, ()))
            if len(kids) == 1:
                return comp(kids[0])
            ch_multi[u] = [comp(k) for k in kids]
            return u

        m_root = comp(raw_root)
        ch_l, r_l = binarize_tree(ch_multi, m_root, False)
        ch_r, r_r = binarize_tree(ch_multi, m_root, True)
        return [
            ('ncbi_left', ch_l, r_l, dict(s_leaf_name)),
            ('ncbi_right', ch_r, r_r, dict(s_leaf_name)),
        ]

    @staticmethod
    def _build_par(nodes: list[dict], root: int) -> dict[int, int]:
        par = {root: -1}
        stk = [root]
        while stk:
            u = stk.pop()
            for c in nodes[u]['children']:
                par[c] = u
                stk.append(c)
        return par

    def evaluate_local_clade(self, rooted_newicks: list[str], q_members: list[str], p_members: list[str]) -> dict:
        qm_set, pm_set = set(q_members), set(p_members)
        ev_members = qm_set | pm_set
        if len(qm_set) < 2 or len(pm_set) < 2 or not rooted_newicks or len(ev_members) > 35:
            return {'status': 'ineligible_size_or_roots', 'new_role': None}

        tip_sp, sp_to_tid = {}, {}
        q_sps, p_sps = set(), set()
        for lbl in sorted(ev_members):
            sp_k = self.species_id_of_tip(lbl)
            m = re.search(r'@@(\d+)$', lbl)
            if not sp_k or not m:
                continue
            tip_sp[lbl] = sp_k
            sp_to_tid[sp_k] = m.group(1)
            (q_sps if lbl in qm_set else p_sps).add(sp_k)

        if len(tip_sp) / len(ev_members) < 0.80 or len(q_sps) < 2 or len(p_sps) < 2 or (q_sps & p_sps):
            return {'status': 'ineligible_species_alignment', 'new_role': None}

        s_refs = self.build_species_refinements(sp_to_tid)
        inferred_dirs = set()
        min_d3, min_d4 = math.inf, math.inf

        for r_nwk in rooted_newicks:
            try:
                nodes, root = parse_tree(r_nwk)
            except ValueError:
                continue
            par = self._build_par(nodes, root)
            active = collections.defaultdict(set)
            kept_tips = [i for i, nd in enumerate(nodes) if not nd['children'] and nd['name'] in tip_sp]
            if len(kept_tips) < 4:
                return {'status': 'ineligible_tips_in_tree', 'new_role': None}
            for li in kept_tips:
                cur = li
                while par.get(cur, -1) != -1:
                    p = par[cur]
                    active[p].add(cur)
                    cur = p
            g_ch_raw, g_leaf_sp = {}, {}

            def comp_g(u: int) -> int:
                if not nodes[u]['children']:
                    g_ch_raw[u] = []
                    g_leaf_sp[u] = tip_sp[nodes[u]['name']]
                    return u
                kids = sorted(active.get(u, ()))
                if len(kids) == 1:
                    return comp_g(kids[0])
                g_ch_raw[u] = [comp_g(k) for k in kids]
                return u

            top_u = root
            while len(active.get(top_u, ())) == 1:
                top_u = next(iter(active[top_u]))
            if top_u not in active and nodes[top_u]['children']:
                return {'status': 'ineligible_empty_induced', 'new_role': None}
            g_rt_raw = comp_g(top_u)
            for g_rev in (False, True):
                g_ch, g_rt = binarize_tree(g_ch_raw, g_rt_raw, g_rev)
                for _, s_ch, s_rt, s_ln in s_refs:
                    r3 = exact_dl_vs_dtl_reconcile(g_ch, g_rt, g_leaf_sp, s_ch, s_rt, s_ln, q_sps, p_sps, 2.0, 3.0, 1.0)
                    r4 = exact_dl_vs_dtl_reconcile(g_ch, g_rt, g_leaf_sp, s_ch, s_rt, s_ln, q_sps, p_sps, 2.0, 4.0, 1.0)
                    min_d3 = min(min_d3, r3['delta_dl_minus_dtl'])
                    min_d4 = min(min_d4, r4['delta_dl_minus_dtl'])
                    inferred_dirs.add(r3['dtl_direction'])
                    inferred_dirs.add(r4['dtl_direction'])

        if len(inferred_dirs) == 1 and next(iter(inferred_dirs)) in ('asReceptor', 'asDonor') and min_d3 >= 3.0 and min_d4 >= 2.0:
            return {
                'status': 'consistent_dtl_beats_dl',
                'new_role': next(iter(inferred_dirs)),
                'min_delta_dl_dtl_tau3': min_d3,
                'min_delta_dl_dtl_tau4': min_d4,
            }
        return {'status': 'ambiguous_or_dl_competitive', 'new_role': None}
