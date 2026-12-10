"""Calibrated stringency presets (M1-M4) and taxon-agnostic Cohort-LCA resolution.

Stringency presets align 1-to-1 with HGTstart v1.0.0 cross-kingdom calibration:
  - M1 (M1_hbl1_clean):  minAI=0.0,  minHU=0.0,  minHBL=1.0, minCH=0.0,  dual_scope='auto'
  - M2 (M2_hu20_ch50):   minAI=0.0,  minHU=20.0, minHBL=0.0, minCH=50.0, dual_scope='auto'
  - M3 (M3_ai10_hu25):   minAI=10.0, minHU=25.0, minHBL=0.0, minCH=0.0,  dual_scope='auto'
  - M4 (M4_wave_strict): minAI=45.0, minHU=70.0, minHBL=1.0, minCH=80.0, dual_scope='off'

Explicit CLI metric flags (-minAI, -minHU, -minHBL, -minCH) and -dual-scope
always override preset defaults when supplied by the user. When -preset is
omitted, all metric cutoffs remain 0.0 and dual_scope defaults to 'off' for
100% backward compatibility.
"""
from __future__ import annotations

from dataclasses import dataclass
import os
from typing import Iterable, Optional


@dataclass(frozen=True)
class PresetSpec:
    name: str
    label: str
    minAI: float
    minHU: float
    minHBL: float
    minCH: float
    dual_scope: str


@dataclass(frozen=True)
class CohortLCA:
    taxid: int
    name: str
    rank: str
    distinct_taxids: tuple[int, ...]


PRESET_SPECS: dict[str, PresetSpec] = {
    'M1': PresetSpec('M1', 'M1_hbl1_clean', 0.0, 0.0, 1.0, 0.0, 'auto'),
    'M2': PresetSpec('M2', 'M2_hu20_ch50', 0.0, 20.0, 0.0, 50.0, 'auto'),
    'M3': PresetSpec('M3', 'M3_ai10_hu25', 10.0, 25.0, 0.0, 0.0, 'auto'),
    'M4': PresetSpec('M4', 'M4_wave_strict', 45.0, 70.0, 1.0, 80.0, 'off'),
}

# Universal or cross-supergroup container nodes that are too broad to serve as
# a focal recipient exclusion clade (masking all of Eukaryota or cellular
# organisms would remove sister-kingdom vertical controls).
TOO_BROAD_LCA_TAXIDS = frozenset({
    1,       # root
    131567,  # cellular organisms
    2759,    # Eukaryota
})

_METRIC_FLAG_MAP = {
    'minAI': frozenset({'-minAI', '--minAI'}),
    'minHU': frozenset({'-minHU', '--minHU'}),
    'minHBL': frozenset({'-minHBL', '--minHBL'}),
    'minCH': frozenset({'-minCH', '--minCH'}),
    'dual_scope': frozenset({'-dual-scope', '--dual-scope', '-dual_scope', '--dual_scope'}),
}


def normalize_preset_name(value: Optional[str]) -> Optional[str]:
    if value is None:
        return None
    token = str(value).strip().upper()
    if not token:
        return None
    if token not in PRESET_SPECS:
        raise ValueError(
            "Invalid -preset %r; choose from M1, M2, M3, M4" % (value,)
        )
    return token


def normalize_dual_scope(value: Optional[str]) -> str:
    if value is None:
        return 'off'
    token = str(value).strip().lower()
    if token in ('auto', 'on', 'off'):
        return token
    if token in ('1', 'true', 'yes'):
        return 'on'
    if token in ('0', 'false', 'no'):
        return 'off'
    raise ValueError("Invalid -dual-scope %r; choose from auto, on, off" % (value,))


def add_preset_options(ap) -> None:
    ap.add_argument(
        '-preset', '--preset', default=None,
        help='Calibrated stringency preset: M1 (relaxed patristic), M2 (moderate consensus), '
             'M3 (recommended balanced + dual-scope cohort-LCA in multi-species runs), '
             'or M4 (ultra-strict). Explicit -minAI/-minHU/-minHBL/-minCH override preset values.',
    )
    ap.add_argument(
        '-dual-scope', '--dual-scope', '-dual_scope', '--dual_scope',
        dest='dual_scope', default=None,
        help='auto|on|off: run Cohort-LCA ancestral pass alongside focal-species scope in '
             'multi-species runs so shared pan-clade transfers are not masked by sister-cohort '
             'ingroup saturation (default: auto under M1/M2/M3; off otherwise).',
    )


def _explicit_flags_in_argv(raw_argv: Optional[Iterable[str]]) -> set[str]:
    explicit: set[str] = set()
    if not raw_argv:
        return explicit
    for tok in raw_argv:
        head = str(tok).split('=', 1)[0]
        for field, aliases in _METRIC_FLAG_MAP.items():
            if head in aliases:
                explicit.add(field)
    return explicit


def apply_preset_and_dual_scope(args, raw_argv: Optional[Iterable[str]] = None):
    """Resolve -preset M1..M4 and -dual-scope onto parsed argparse Namespace."""
    explicit = _explicit_flags_in_argv(raw_argv)
    preset_key = normalize_preset_name(getattr(args, 'preset', None))
    args.preset = preset_key

    if preset_key is not None:
        spec = PRESET_SPECS[preset_key]
        for metric in ('minAI', 'minHU', 'minHBL', 'minCH'):
            if metric not in explicit:
                setattr(args, metric, float(getattr(spec, metric)))
        if 'dual_scope' not in explicit and getattr(args, 'dual_scope', None) is None:
            args.dual_scope = spec.dual_scope
    else:
        args.dual_scope = normalize_dual_scope(getattr(args, 'dual_scope', None))

    args.dual_scope = normalize_dual_scope(args.dual_scope)
    return args


def dual_scope_enabled(args) -> bool:
    """Return True when Dual-Scope Cohort-LCA evaluation is permitted for args."""
    mode_val = normalize_dual_scope(getattr(args, 'dual_scope', None))
    if mode_val == 'off':
        return False
    # If the user explicitly locked -opt/--optional to a custom clade, respect
    # their explicit single-scope override unless they forced -dual-scope on.
    if getattr(args, 'optional', None) is not None and mode_val != 'on':
        return False
    return True


def resolve_taxdump_dir(db_or_taxdump: str) -> Optional[str]:
    if not db_or_taxdump:
        return None
    p = os.path.abspath(str(db_or_taxdump))
    for cand in (
        p,
        os.path.join(p, 'routinedatabase', 'taxdump'),
        os.path.join(p, 'taxdump'),
    ):
        if os.path.isfile(os.path.join(cand, 'nodes.dmp')) and os.path.isfile(os.path.join(cand, 'names.dmp')):
            return cand
    return None


def _load_taxonomy_tables(taxdump_dir: str):
    parents: dict[int, int] = {}
    ranks: dict[int, str] = {}
    merged: dict[int, int] = {}
    sci_names: dict[int, str] = {}

    nodes_p = os.path.join(taxdump_dir, 'nodes.dmp')
    with open(nodes_p, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            parts = line.split('\t|\t', 3)
            if len(parts) >= 3 and parts[0].strip().isdigit():
                tid = int(parts[0].strip())
                pid_s = parts[1].strip()
                pid = int(pid_s) if pid_s.isdigit() else tid
                parents[tid] = pid
                ranks[tid] = parts[2].strip()

    merged_p = os.path.join(taxdump_dir, 'merged.dmp')
    if os.path.isfile(merged_p):
        with open(merged_p, 'r', encoding='utf-8', errors='replace') as f:
            for line in f:
                parts = line.split('\t|', 2)
                if len(parts) >= 2:
                    old_s = parts[0].strip()
                    new_s = parts[1].strip()
                    if old_s.isdigit() and new_s.isdigit():
                        merged[int(old_s)] = int(new_s)

    names_p = os.path.join(taxdump_dir, 'names.dmp')
    with open(names_p, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            if 'scientific name' not in line:
                continue
            parts = [x.strip() for x in line.split('|')]
            if len(parts) >= 4 and parts[3] == 'scientific name' and parts[0].isdigit():
                sci_names[int(parts[0])] = parts[1]

    return parents, ranks, merged, sci_names


_TAX_CACHE: dict[tuple[str, float], tuple[dict[int, int], dict[int, str], dict[int, int], dict[int, str]]] = {}


def get_taxonomy_tables(taxdump_dir: str):
    nodes_p = os.path.join(taxdump_dir, 'nodes.dmp')
    mtime = os.path.getmtime(nodes_p)
    key = (os.path.realpath(taxdump_dir), mtime)
    cached = _TAX_CACHE.get(key)
    if cached is None:
        cached = _load_taxonomy_tables(taxdump_dir)
        if len(_TAX_CACHE) >= 4:
            _TAX_CACHE.clear()
        _TAX_CACHE[key] = cached
    return cached


def _lineage_root_to_tip(tid: int, parents: dict[int, int]) -> list[int]:
    if tid not in parents:
        return []
    chain = [tid]
    seen = {tid}
    cur = tid
    while True:
        par = parents.get(cur, cur)
        if par == cur or par in seen or par not in parents:
            break
        chain.append(par)
        seen.add(par)
        cur = par
    chain.reverse()
    return chain


def compute_cohort_lca(
    taxids: Iterable[str | int],
    db_or_taxdump: str,
) -> Optional[CohortLCA]:
    """Compute the Lowest Common Ancestor clade of >=2 distinct cohort species.

    Returns None when:
      - Fewer than 2 distinct valid taxids exist (e.g. singlegenome N=1, where
        LCA == self so Scope 2 is redundant and singlegenome remains 100% invariant);
      - Any taxid cannot be resolved in nodes.dmp/merged.dmp; or
      - The LCA climbs to an uninformative cross-domain/eukaryotic root
        (root=1, cellular organisms=131567, Eukaryota=2759), preserving
        sister-kingdom vertical ingroup controls.
    """
    taxdump_dir = resolve_taxdump_dir(db_or_taxdump)
    if not taxdump_dir:
        return None
    parents, ranks, merged, sci_names = get_taxonomy_tables(taxdump_dir)

    resolved: set[int] = set()
    for raw in taxids:
        for tok in str(raw).split(','):
            s = tok.strip()
            if not s or not s.isdigit():
                continue
            t = int(s)
            t = merged.get(t, t)
            if t in parents:
                resolved.add(t)

    if len(resolved) < 2:
        return None

    sorted_tids = tuple(sorted(resolved))
    paths = [_lineage_root_to_tip(t, parents) for t in sorted_tids]
    if any(not p for p in paths):
        return None

    lca_tid = paths[0][0]
    min_len = min(len(p) for p in paths)
    for depth in range(min_len):
        val = paths[0][depth]
        if all(p[depth] == val for p in paths):
            lca_tid = val
        else:
            break

    if lca_tid in TOO_BROAD_LCA_TAXIDS:
        return None
    # Also avoid trivial equality when all distinct taxids happen to collapse
    # onto one ancestor that is itself one of the input leaves ONLY if len==1
    # (handled above); if e.g. species + subspecies collapse to species with 1
    # species, check if lca is species rank.
    rank = ranks.get(lca_tid, 'no rank')
    if rank in ('species', 'subspecies', 'strain', 'forma', 'varietas'):
        return None

    name = sci_names.get(lca_tid, '').strip()
    if not name:
        return None
    return CohortLCA(
        taxid=lca_tid,
        name=name,
        rank=rank,
        distinct_taxids=sorted_tids,
    )


def resolve_run_cohort_lca(args) -> Optional[CohortLCA]:
    """Resolve and cache CohortLCA for a multi-species caller args Namespace."""
    cached = getattr(args, '_cached_cohort_lca', '__UNSET__')
    if cached != '__UNSET__':
        return cached
    if not dual_scope_enabled(args):
        args._cached_cohort_lca = None
        return None
    raw_ids = getattr(args, 'ids', None)
    if not raw_ids:
        id_str = getattr(args, 'id', '') or ''
        raw_ids = [x for x in str(id_str).split(',') if x.strip()]
    if len(raw_ids) < 2:
        args._cached_cohort_lca = None
        return None
    lca = compute_cohort_lca(raw_ids, getattr(args, 'db', ''))
    args._cached_cohort_lca = lca
    return lca
