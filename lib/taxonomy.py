#!/usr/bin/env python3
"""taxonomy — shared NCBI taxdump / BUSCO-lineage resolution.

Single source of truth for turning a taxid into a BUSCO lineage name. Both
blocks/coregene (standalone -id mode) and lib/caller_steps (batch step0_coregene,
which resolves once for every species then fans out in parallel) import from here,
so the ~3GB taxdump (nodes.dmp + names.dmp + merged.dmp) is parsed exactly once
per process instead of once per species.
"""
import os
import re


def _rdbase(dbpath):
    """routinedatabase/ layout: deps under db/routinedatabase/; fall back to db top level."""
    rd = os.path.join(dbpath, 'routinedatabase')
    return rd if os.path.isdir(rd) else dbpath


# TaxonID -> BUSCO lineage mapping (major clades)
TAXID_LINEAGE = {
    2759: 'eukaryota_odb10',    # Eukaryota
    33090: 'viridiplantae_odb10',  # Viridiplantae
    4751: 'fungi_odb10',        # Fungi
    33208: 'metazoa_odb10',     # Metazoa
    33634: 'stramenopiles_odb10',  # Stramenopiles (Phaeodactylum=2850 is under this)
    2: 'bacteria_odb12',        # Bacteria
    2157: 'archaea_odb12',      # Archaea
}


def load_lineage_index(dbpath):
    """Parse nodes.dmp / names.dmp / merged.dmp once.

    Returns (parent, name, available) where `available` maps a normalized
    scientific name (lowercase, spaces) to the BUSCO lineage directory name.
    """
    rd = _rdbase(dbpath)
    parent = {}
    name = {}

    nodes_file = os.path.join(rd, 'taxdump', 'nodes.dmp')
    merged_file = os.path.join(rd, 'taxdump', 'merged.dmp')
    names_file = os.path.join(rd, 'taxdump', 'names.dmp')

    if os.path.exists(nodes_file):
        with open(nodes_file) as f:
            for line in f:
                parts = line.strip().split('\t|\t')
                if len(parts) >= 3:
                    parent[parts[0].strip()] = parts[1].strip()

    if os.path.exists(merged_file):
        with open(merged_file) as f:
            for line in f:
                parts = line.strip().split('\t|\t')
                if len(parts) >= 2:
                    parent[parts[0].strip()] = parts[1].strip()

    if os.path.exists(names_file):
        with open(names_file) as f:
            for line in f:
                if 'scientific name' in line:
                    parts = line.strip().split('\t|\t')
                    if len(parts) >= 2:
                        name[parts[0].strip()] = parts[1].strip()

    available = {}
    ldir = os.path.join(rd, 'lineages')
    if os.path.isdir(ldir):
        for d in os.listdir(ldir):
            full = os.path.join(ldir, d)
            if os.path.isdir(full) and d not in ('information', 'lineages'):
                key = re.sub(r'_odb\d+$', '', d).replace('_', ' ').lower()
                available[key] = d

    return parent, name, available


def resolve_lineage(taxid, dbpath, tax=None):
    """Auto-select the most specific BUSCO lineage for a taxid.

    `tax` is an optional pre-parsed (parent, name, available) triple so a batch
    caller parses the taxdump once and resolves many taxids against it.
    """
    if not taxid:
        return ''
    parent, name, available = tax if tax is not None else load_lineage_index(dbpath)

    ldir = os.path.join(_rdbase(dbpath), 'lineages')
    ldir_list = os.listdir(ldir) if os.path.isdir(ldir) else []

    tid = str(taxid)
    for _ in range(30):
        sci = name.get(tid, '').lower()
        if sci and sci in available:
            return available[sci]
        try:
            iid = int(tid)
        except ValueError:
            iid = 0
        if iid in TAXID_LINEAGE and TAXID_LINEAGE[iid] in ldir_list:
            return TAXID_LINEAGE[iid]
        tid = parent.get(tid, '1')
        if tid in ('1', '131567'):
            break

    for fb in ('eukaryota_odb10', 'bacteria_odb12', 'archaea_odb12'):
        if fb in ldir_list:
            return fb
    return ''
