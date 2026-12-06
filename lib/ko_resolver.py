"""Offline-first KEGG Orthology (KO, K\\d{5}) resolver for HGTstart.

Resolves exact `K\\d{5}` identifiers without runtime network access by combining:
  1. Direct Swiss-Prot / KEGG `org:gene -> K\\d{5}` links bundled in
     `lib/data/kegg_ko_offline.json.gz` (plus optional workdir cache if present);
  2. Explicit `K\\d{5}` tokens already present in `KEGGTerm` or `KO`;
  3. Exact `EC` cross-references (`[EC:x.y.z.w]` -> `K\\d{5}`);
  4. Specific enzymatic Gene Ontology cross-references (`ec2go` `GO:\\d{7}` -> `K\\d{5}`,
     restricted to unambiguous <=2-KO enzymatic activities).

Unmapped genes remain `'NA'` (never guessed).
"""
from __future__ import annotations

from functools import lru_cache
import gzip
import json
from pathlib import Path
import re

NA_VALUES = {'', '.', '-', 'NA', 'N/A', 'None', None}
KO_RE = re.compile(r'\b(K\d{5})\b')
KEGG_GENE_RE = re.compile(r'(?:^|[\s;])([a-z][a-z0-9_]*:[A-Za-z0-9_.-]+)')
EC_RE = re.compile(r'(?:EC[:\s]|\[EC:)(\d+\.\d+\.\d+\.\d+)\b')
GO_RE = re.compile(r'\b(GO:\d{7})\b')


@lru_cache(maxsize=1)
def load_offline_ko_catalog() -> dict:
    path = Path(__file__).resolve().parent / 'data' / 'kegg_ko_offline.json.gz'
    if not path.is_file():
        return {'gene_to_ko': {}, 'ec_to_ko': {}, 'go_to_ko': {}}
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        data = json.load(stream)
    return {
        'gene_to_ko': data.get('gene_to_ko') or {},
        'ec_to_ko': data.get('ec_to_ko') or {},
        'go_to_ko': data.get('go_to_ko') or {},
    }


def _dedup_valid_kos(candidates) -> list[str]:
    seen = set()
    out = []
    for item in candidates:
        for tok in str(item).replace(',', ';').split(';'):
            tok = tok.strip()
            if re.fullmatch(r'K\d{5}', tok) and tok not in seen:
                seen.add(tok)
                out.append(tok)
    return sorted(out)


def resolve_ko_from_annotations(
    kegg_term: str = 'NA',
    go_term: str = 'NA',
    description: str = 'NA',
    existing_ko: str = 'NA',
) -> tuple[str, str, str, str]:
    """Return `(KO, KOSource, KOStatus, KOEvidence)` with verified `K\\d{5}` IDs or `'NA'`."""
    if existing_ko not in NA_VALUES:
        explicit = _dedup_valid_kos([existing_ko])
        if explicit:
            return ';'.join(explicit), 'existing_annotation', 'mapped', ';'.join(explicit)

    if kegg_term not in NA_VALUES:
        inline = _dedup_valid_kos(KO_RE.findall(str(kegg_term)))
        if inline:
            return (
                ';'.join(inline),
                'KEGGTerm_inline_KO',
                'swissprot_kegg_homology_transfer',
                ';'.join(f'https://www.kegg.jp/entry/ko:{k}' for k in inline),
            )

    catalog = load_offline_ko_catalog()
    gene_to_ko = catalog['gene_to_ko']
    ec_to_ko = catalog['ec_to_ko']
    go_to_ko = catalog['go_to_ko']

    # 1. Exact Swiss-Prot KEGG gene cross-reference -> KO
    if kegg_term not in NA_VALUES and gene_to_ko:
        genes = []
        for match in KEGG_GENE_RE.findall(str(kegg_term)):
            if match not in genes:
                genes.append(match)
        mapped_kos = []
        matched_genes = []
        for g in genes:
            ko_val = gene_to_ko.get(g)
            if ko_val:
                mapped_kos.append(ko_val)
                matched_genes.append(g)
        kos = _dedup_valid_kos(mapped_kos)
        if kos:
            return (
                ';'.join(kos),
                'KEGG_REST_gene_link_offline_snapshot',
                'swissprot_kegg_homology_transfer',
                ';'.join(f'https://www.kegg.jp/entry/{g}' for g in matched_genes[:4]),
            )

    # 2. Explicit EC number in KEGGTerm or Description -> KO
    ec_candidates = []
    for text in (kegg_term, description):
        if text not in NA_VALUES:
            ec_candidates.extend(EC_RE.findall(str(text)))
    if ec_candidates and ec_to_ko:
        mapped_ec_kos = []
        matched_ecs = []
        for ec in dict.fromkeys(ec_candidates):
            ko_val = ec_to_ko.get(ec)
            if ko_val:
                mapped_ec_kos.append(ko_val)
                matched_ecs.append(ec)
        kos = _dedup_valid_kos(mapped_ec_kos)
        if 1 <= len(kos) <= 4:
            return (
                ';'.join(kos),
                'KEGG_EC_link_offline_snapshot',
                'ec_orthology_transfer',
                ';'.join(f'EC:{e}' for e in matched_ecs[:4]),
            )

    # 3. Specific enzymatic GO term (Gene Ontology ec2go -> KEGG EC -> KO, <=2 KOs per GO)
    if go_term not in NA_VALUES and go_to_ko:
        go_ids = list(dict.fromkeys(GO_RE.findall(str(go_term))))
        mapped_go_kos = []
        matched_gos = []
        for gid in go_ids:
            ko_val = go_to_ko.get(gid)
            if ko_val:
                toks = _dedup_valid_kos([ko_val])
                if 1 <= len(toks) <= 2:
                    mapped_go_kos.extend(toks)
                    matched_gos.append(gid)
        kos = _dedup_valid_kos(mapped_go_kos)
        if 1 <= len(kos) <= 3:
            return (
                ';'.join(kos),
                'GO_ec2go_KEGG_KO_offline_snapshot',
                'enzymatic_go_orthology_transfer',
                ';'.join(matched_gos[:4]),
            )

    return 'NA', 'NA', 'no_verified_mapping', 'NA'
