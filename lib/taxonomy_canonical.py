"""Canonical taxonomy prefix & clade equivalence for HGTstart Step 2/3 (dev19.11).

Unifies tree-header taxonomy prefixes across:
  1. OMAmer / `thin_dual` `subdb` dotted supergroup headers (`Archaeplastida.Viridiplantae--`,
     `Archaeplastida.Rhodophyta--`, `Archaeplastida--Glaucophyta--`, `Opisthokonta.Metazoa--`,
     `Opisthokonta.Fungi--`, `Opisthokonta.{Choanoflagellata,Ichthyosporea,Filasterea,Rotosphaerida,Aphelida}--`,
     `Chromalveolate--{Stramenopiles,Alveolata,Cryptophyta,Haptophyta,Rhizaria}--`);
  2. `exclude/subdb` headers (`NA--Discosea--`, `NA--Evosea--` -> `Amoebozoa`;
     `NA--{Euglenozoa,Fornicata,Heterolobosea,Parabasalia,Preaxostyla}--` -> `Excavata`;
     11 bare viral realm headers `*virae--` -> `Viruses`);
  3. Query headers generated from NCBI 2024/2025 `taxdump` (`Viridiplantae--`, `Rhodophyta--`,
     new archaeal kingdoms `Methanobacteriati`/`Thermoproteati`/`Promethearchaeati`/`Nanobdellati` -> `Archaea`,
     new bacterial kingdoms `Bacillati`/`Pseudomonadati`/`Thermotogati`/`Fusobacteriati` -> `Bacteria`,
     and basal `Eukaryota--NA--...@@2762` Glaucophyta resolved via `@@taxid`).
"""
from __future__ import annotations

import re
from typing import Dict, Iterable, Optional, Set, Tuple

ARCHAEA_KINGDOM_ALIASES: Set[str] = {
    'Archaea',
    'Methanobacteriati',
    'Thermoproteati',
    'Promethearchaeati',
    'Nanobdellati',
}

BACTERIA_KINGDOM_ALIASES: Set[str] = {
    'Bacteria',
    'Bacillati',
    'Pseudomonadati',
    'Thermotogati',
    'Fusobacteriati',
}

VIRUS_REALM_ALIASES: Set[str] = {
    'Viruses',
    'Abadenavirae',
    'Bamfordvirae',
    'Helvetiavirae',
    'Heunggongvirae',
    'Loebvirae',
    'Orthornavirae',
    'Pararnavirae',
    'Sangervirae',
    'Shotokuvirae',
    'Trapavirae',
    'Zilligvirae',
    'Monodnaviria',
    'Riboviria',
    'Varidnaviria',
    'Duplodnaviria',
    'Adnaviria',
    'Ribozyviria',
}

AMOEBOZOA_PHYLA: Set[str] = {
    'Amoebozoa',
    'Discosea',
    'Evosea',
    'Tubulinea',
    'Archamoebae',
    'Mycetozoa',
    'Eumycetozoa',
}

EXCAVATA_PHYLA: Set[str] = {
    'Excavata',
    'Discoba',
    'Metamonada',
    'Euglenozoa',
    'Fornicata',
    'Heterolobosea',
    'Parabasalia',
    'Preaxostyla',
}

SAR_PHYLA: Set[str] = {
    'Stramenopiles',
    'Alveolata',
    'Cryptophyta',
    'Cryptophyceae',
    'Haptophyta',
    'Rhizaria',
}

ARCHAEPLASTIDA_CLADES: Set[str] = {
    'Viridiplantae',
    'Rhodophyta',
    'Glaucophyta',
}

UNICELLULAR_OPISTHOKONTS: Set[str] = {
    'Aphelida',
    'Choanoflagellata',
    'Filasterea',
    'Ichthyosporea',
    'Rotosphaerida',
}

# Authoritative NCBI taxids for canonical clades (used as taxdump-backed fallback/verification)
CLADE_TAXIDS: Dict[str, Tuple[str, ...]] = {
    'Bacteria': ('2',),
    'Archaea': ('2157',),
    'Viruses': ('10239',),
    'Viridiplantae': ('33090',),
    'Rhodophyta': ('2763',),
    'Glaucophyta': ('38254', '3027285', '2762'),
    'Archaeplastida': ('33090', '2763', '38254', '3027285'),
    'Metazoa': ('33208',),
    'Fungi': ('4751',),
    'Choanoflagellata': ('28009',),
    'Ichthyosporea': ('127916',),
    'Filasterea': ('42461', '2687318'),
    'Rotosphaerida': ('2686027',),
    'Aphelida': ('1536429',),
    'Stramenopiles': ('33634',),
    'Alveolata': ('33630',),
    'Cryptophyta': ('3027',),
    'Haptophyta': ('2830',),
    'Rhizaria': ('543769',),
    'Chromalveolate': ('33634', '33630', '3027', '2830', '543769'),
    'Amoebozoa': ('554915',),
    'Excavata': ('2611352', '2611341'),
    'Apusozoa': ('172820',),
}

EUKARYOTIC_CANONICAL_CLADES: Set[str] = (
    ARCHAEPLASTIDA_CLADES
    | {'Archaeplastida', 'Metazoa', 'Fungi', 'Opisthokonta', 'Chromalveolate',
       'Amoebozoa', 'Excavata', 'Apusozoa', 'Eukaryota', 'Eukaryotes'}
    | UNICELLULAR_OPISTHOKONTS
    | {'Stramenopiles', 'Alveolata', 'Cryptophyta', 'Haptophyta', 'Rhizaria'}
)


def extract_taxid(name: str) -> Optional[str]:
    """Return numeric `@@taxid` suffix from a sequence or tree filename if present."""
    if not name or '@@' not in name:
        return None
    tail = name.rsplit('@@', 1)[-1]
    for suf in ('.treefile', '.readable.tree', '.tree', '.tre'):
        if tail.endswith(suf):
            tail = tail[:-len(suf)]
            break
    return tail if tail.isdigit() else None


def parse_header_terms(name: str) -> Tuple[str, str]:
    """Extract `(term1, term2)` taxonomy prefix from a leaf/tree name without scanning species/ID."""
    if not name:
        return '', ''
    core = name.rsplit('@@', 1)[0]
    parts = core.split('--')
    if len(parts) >= 3:
        return parts[0].strip(), parts[1].strip()
    if len(parts) == 2:
        return parts[0].strip(), ''
    return '', ''


def _taxid_ancestors(taxid: Optional[str], parent_map: Optional[Dict[str, str]],
                     merged_map: Optional[Dict[str, str]] = None) -> Set[str]:
    if not taxid or not parent_map:
        return set()
    cur = merged_map.get(taxid, taxid) if merged_map else taxid
    seen: Set[str] = set()
    for _ in range(120):
        if not cur or cur in seen:
            break
        seen.add(cur)
        nxt = parent_map.get(cur)
        if not nxt or nxt == cur:
            break
        cur = merged_map.get(nxt, nxt) if merged_map else nxt
    return seen


def resolve_clade_from_taxid(
    taxid: Optional[str],
    parent_map: Optional[Dict[str, str]] = None,
    merged_map: Optional[Dict[str, str]] = None,
) -> Optional[str]:
    """Resolve specific canonical recipient/donor clade from `taxid` + `nodes.dmp` parent map."""
    anc = _taxid_ancestors(taxid, parent_map, merged_map)
    if not anc:
        return None
    # Ordered most-specific first
    ordered_checks = (
        ('Bacteria', ('2',)),
        ('Archaea', ('2157',)),
        ('Viruses', ('10239',)),
        ('Viridiplantae', ('33090',)),
        ('Rhodophyta', ('2763',)),
        ('Glaucophyta', ('38254', '3027285', '2762')),
        ('Metazoa', ('33208',)),
        ('Fungi', ('4751',)),
        ('Choanoflagellata', ('28009',)),
        ('Ichthyosporea', ('127916',)),
        ('Filasterea', ('42461', '2687318')),
        ('Rotosphaerida', ('2686027',)),
        ('Aphelida', ('1536429',)),
        ('Stramenopiles', ('33634',)),
        ('Alveolata', ('33630',)),
        ('Cryptophyta', ('3027',)),
        ('Haptophyta', ('2830',)),
        ('Rhizaria', ('543769',)),
        ('Amoebozoa', ('554915',)),
        ('Excavata', ('2611352', '2611341')),
        ('Apusozoa', ('172820',)),
    )
    for clade, tids in ordered_checks:
        if any(t in anc for t in tids):
            return clade
    return None


def canonical_clade(
    kingdom: str,
    phylum: Optional[str] = None,
    taxid: Optional[str] = None,
    parent_map: Optional[Dict[str, str]] = None,
    merged_map: Optional[Dict[str, str]] = None,
) -> str:
    """Resolve `(kingdom, phylum)` (and optional `taxid`) to its canonical clade keyword."""
    k_str = (kingdom or '').strip()
    p_str = (phylum or '').strip()
    tokens = [t for t in k_str.split('.') if t]

    if p_str == 'Cryptophyceae':
        p_str = 'Cryptophyta'
    if k_str == 'Cryptophyceae':
        return 'Cryptophyta'
    if p_str in ('Glaucophyta', 'Glaucocystophyceae') or 'Glaucophyta' in tokens or 'Glaucocystophyceae' in tokens:
        return 'Glaucophyta'

    # 1. Opisthokonta split (Fungi / Metazoa / unicellular Opisthokonts)
    separate_fm = [name for name in ('Fungi', 'Metazoa') if name in tokens]
    if len(separate_fm) > 1:
        raise ValueError('Conflicting Fungi/Metazoa recipient category: ' + k_str)
    if separate_fm:
        return separate_fm[0]
    for uo in UNICELLULAR_OPISTHOKONTS:
        if uo in tokens or p_str == uo:
            return uo
    if k_str == 'Opisthokonta':
        by_tax = resolve_clade_from_taxid(taxid, parent_map, merged_map)
        if by_tax and by_tax != 'Opisthokonta':
            return by_tax
        raise ValueError(
            'Recipient label Opisthokonta is ambiguous after splitting Fungi/Metazoa; '
            'use the verified child category in tree labels.'
        )

    # 2. Archaeplastida split (Viridiplantae / Rhodophyta / Glaucophyta)
    if 'Viridiplantae' in tokens or p_str in ('Streptophyta', 'Chlorophyta', 'Prasinodermophyta', 'Tracheophyta'):
        return 'Viridiplantae'
    if 'Rhodophyta' in tokens or p_str == 'Rhodophyta':
        return 'Rhodophyta'
    if k_str == 'Archaeplastida':
        if p_str and p_str != 'NA':
            return 'Glaucophyta' if p_str in ('Glaucophyta', 'Glaucocystophyceae') else p_str
        by_tax = resolve_clade_from_taxid(taxid, parent_map, merged_map)
        if by_tax:
            return by_tax
        return 'Archaeplastida'

    # 3. Prokaryotic domains & new NCBI 2024/2025 kingdom names
    if any(t in BACTERIA_KINGDOM_ALIASES for t in tokens):
        return 'Bacteria'
    if any(t in ARCHAEA_KINGDOM_ALIASES for t in tokens):
        return 'Archaea'

    # 4. Viral realms (`Viruses`, `Viruses.*`, and bare `*virae` realms)
    if any(t in VIRUS_REALM_ALIASES or t.endswith(('virae', 'viria')) for t in tokens):
        return 'Viruses'

    # 5. SAR / Chromalveolate phyla
    if k_str in SAR_PHYLA:
        return 'Cryptophyta' if k_str == 'Cryptophyceae' else k_str
    if 'Chromalveolat' in k_str:
        if p_str and p_str != 'NA':
            return 'Cryptophyta' if p_str == 'Cryptophyceae' else p_str
        by_tax = resolve_clade_from_taxid(taxid, parent_map, merged_map)
        if by_tax:
            return by_tax
        return 'Chromalveolate'

    # 6. Amoebozoa & Excavata (including `exclude/subdb` `NA--Discosea` / `NA--Euglenozoa`)
    if 'Amoebozoa' in tokens or p_str in AMOEBOZOA_PHYLA or k_str in AMOEBOZOA_PHYLA:
        return 'Amoebozoa'
    if 'Excavata' in tokens or p_str in EXCAVATA_PHYLA or k_str in EXCAVATA_PHYLA:
        return 'Excavata'
    if 'Apusozoa' in tokens or p_str == 'Apusozoa':
        return 'Apusozoa'

    # 7. Basal Eukaryota / NA disambiguation via `@@taxid` (e.g. `Eukaryota--NA--Cyanophora_paradoxa@@2762`)
    if k_str in ('Eukaryota', 'Eukaryotes', 'NA', ''):
        by_tax = resolve_clade_from_taxid(taxid, parent_map, merged_map)
        if by_tax:
            return by_tax
        if k_str in ('Eukaryota', 'Eukaryotes') and p_str and p_str != 'NA':
            return p_str
        if k_str == 'NA' and p_str in SAR_PHYLA:
            return 'Cryptophyta' if p_str == 'Cryptophyceae' else p_str

    return k_str


def canonical_clade_for_leaf(
    leaf_name: str,
    parent_map: Optional[Dict[str, str]] = None,
    merged_map: Optional[Dict[str, str]] = None,
) -> str:
    """Resolve a full sequence/leaf name (`Term1--Term2--Species.ID@@taxid`) to its canonical clade."""
    t1, t2 = parse_header_terms(leaf_name)
    tid = extract_taxid(leaf_name)
    if not t1 and not t2:
        by_tax = resolve_clade_from_taxid(tid, parent_map, merged_map)
        return by_tax or ''
    if t1 == 'Opisthokonta' and not t2:
        by_tax = resolve_clade_from_taxid(tid, parent_map, merged_map)
        return by_tax or 'Opisthokonta'
    try:
        return canonical_clade(t1, t2, taxid=tid, parent_map=parent_map, merged_map=merged_map)
    except ValueError:
        return t1


def should_skip_donor(thisdonor: str, selfphylum: str) -> bool:
    """Return True when `thisdonor` represents the query's own recipient clade (or its parent supergroup).

    Preserves the historic within-Fungi screening exception (`thisdonor == 'Fungi' and selfphylum == 'Fungi'`).
    """
    d_raw = (thisdonor or '').strip()
    s_raw = (selfphylum or '').strip()
    if not d_raw or not s_raw:
        return False
    if d_raw == 'Fungi' and s_raw == 'Fungi':
        return False

    d_can = canonical_clade(d_raw) if d_raw != 'Opisthokonta' else 'Opisthokonta'
    s_can = canonical_clade(s_raw) if s_raw != 'Opisthokonta' else 'Opisthokonta'
    if d_can == s_can:
        return True

    # Broad parent supergroup donors must not run as foreign donors against their own member phyla
    if d_raw == 'Archaeplastida' and s_can in ARCHAEPLASTIDA_CLADES:
        return True
    if d_raw in ('Chromalveolate', 'Chromalveolat') and s_can in {
        'Stramenopiles', 'Alveolata', 'Cryptophyta', 'Haptophyta', 'Rhizaria'
    }:
        return True
    if d_raw == 'Opisthokonta' and (s_can in {'Fungi', 'Metazoa'} | UNICELLULAR_OPISTHOKONTS):
        return True
    return False


def is_same_recipient_clade(
    leaf_name: str,
    self_group: str,
    parent_map: Optional[Dict[str, str]] = None,
    merged_map: Optional[Dict[str, str]] = None,
) -> bool:
    """Return True if `leaf_name` belongs to the query's own `self_group` clade."""
    if not leaf_name or not self_group:
        return False
    s_can = canonical_clade(self_group) if self_group != 'Opisthokonta' else 'Opisthokonta'
    leaf_can = canonical_clade_for_leaf(leaf_name, parent_map=parent_map, merged_map=merged_map)
    if leaf_can and leaf_can == s_can:
        return True
    tid = extract_taxid(leaf_name)
    target_tids = CLADE_TAXIDS.get(s_can, ())
    if tid and target_tids and parent_map:
        anc = _taxid_ancestors(tid, parent_map, merged_map)
        if any(t in anc for t in target_tids):
            return True
    return False


def domain_cohort_of_leaf(
    leaf_name: str,
    parent_map: Optional[Dict[str, str]] = None,
    merged_map: Optional[Dict[str, str]] = None,
) -> str:
    """Classify an `MSMH_OUT` sequence name into `'prohgt'`, `'eukhgt'`, `'virhgt'`, or `'hgt'`."""
    clade = canonical_clade_for_leaf(leaf_name, parent_map=parent_map, merged_map=merged_map)
    if clade in ('Bacteria', 'Archaea'):
        return 'prohgt'
    if clade == 'Viruses':
        return 'virhgt'
    if clade in EUKARYOTIC_CANONICAL_CLADES:
        return 'eukhgt'
    return 'hgt'
