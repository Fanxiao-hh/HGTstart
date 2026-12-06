"""Canonical taxonomy naming: taxid -> kingdom--phylum bucket.

Extracted from callers/hgtstartdb._get_long_name (the authoritative naming used
when the database subdb buckets were built). MSMH_OUT donor names in
HGT_final_info.txt carry the raw NCBI hierarchy (e.g.
``Bacteria.Chlamydiae--Chlamydiia--Parachlamydia_sp..WP_...@@2052048``) while the
subdb buckets are normalized (``Bacteria--Chlamydiota``). The taxid is the stable
join key: rebuild the long name from the (hand-modified, GTDB-phylum) taxdump and
take the ``kingdom--phylum`` head as the bucket.
"""

import os


_CHROMALVEOLATE = {33630: ("Chromalveolate", "Alveolata"),
                   543769: ("Chromalveolate", "Rhizaria"),
                   33634: ("Chromalveolate", "Stramenopiles"),
                   3027: ("Chromalveolate", "Cryptophyta"),
                   2830: ("Chromalveolate", "Haptophyta")}

_GLAUCOPHYTA = {38254: ("Archaeplastida", "Glaucophyta")}


def load_taxdump(taxdir):
    """Load (parent, rank, names) from an NCBI taxdump dir (merged.dmp optional)."""
    parent, rank_val, names = {}, {}, {}
    merged_path = os.path.join(taxdir, "merged.dmp")
    if os.path.exists(merged_path):
        with open(merged_path) as f:
            for line in f:
                parts = line.rstrip('\t|\n').split('\t|\t')
                if len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
                    parent[int(parts[0])] = int(parts[1])
    with open(os.path.join(taxdir, "nodes.dmp")) as f:
        for line in f:
            parts = line.rstrip('\t|\n').split('\t|\t')
            if len(parts) >= 3 and parts[0].isdigit():
                tid, pid, rnk = int(parts[0]), int(parts[1]), parts[2].strip()
                if tid != pid and tid not in parent:
                    parent[tid] = pid
                rank_val[tid] = rnk
    with open(os.path.join(taxdir, "names.dmp")) as f:
        for line in f:
            parts = line.rstrip('\t|\n').split('\t|\t')
            if len(parts) >= 4 and parts[3] == "scientific name" and parts[0].isdigit():
                names[int(parts[0])] = parts[1].strip()
    return parent, rank_val, names


def get_long_name(taxid, protein_id, parent, rank_val, names):
    """Build kingdom--phylum--species.protein_id@@taxid (mirrors hgtstartdb._get_long_name)."""
    if protein_id and "@@" in protein_id:
        protein_id = protein_id.split("@@")[0]
    orig_taxid = taxid
    try:
        taxid = int(taxid)
    except (ValueError, TypeError):
        return "NA--NA--NA.%s@@%s" % (protein_id, orig_taxid)

    species = genus = phylum = kingdom = superkingdom = "NA"
    springid = None

    for _ in range(100):
        if taxid in _CHROMALVEOLATE:
            kingdom, phylum = _CHROMALVEOLATE[taxid]
            break
        if taxid in _GLAUCOPHYTA:
            kingdom, phylum = _GLAUCOPHYTA[taxid]
            break

        name = names.get(taxid, "NA").rstrip().replace('.', '')
        rnk = rank_val.get(taxid, "").strip()

        if name == "Opisthokonta":
            springname = names.get(springid, "NA") if springid else "NA"
            kingdom = "Opisthokonta.%s" % springname
            break

        if rnk == "species":
            species = name.replace(' ', '_')
        elif rnk == "genus":
            genus = name
        elif rnk == "phylum":
            phylum = name
        elif rnk == "kingdom":
            kingdom = name
        elif rnk == "superkingdom":
            superkingdom = name
            break

        springid = taxid
        taxid = parent.get(taxid)
        if taxid is None:
            break

    if superkingdom in ("Archaea", "Bacteria"):
        kingdom = superkingdom
    if phylum == "Rhodophyta":
        kingdom = phylum
    if species == "NA":
        species = genus

    return "%s--%s--%s.%s@@%s" % (kingdom, phylum, species, protein_id, orig_taxid)


def msmh_taxid(msmh_name):
    """MSMH_OUT name -> taxid (int) or None."""
    if not msmh_name or '@@' not in msmh_name:
        return None
    t = msmh_name.rsplit('@@', 1)[1].strip()
    try:
        return int(t)
    except ValueError:
        return None


def canonical_bucket(taxid, parent, rank_val, names):
    """taxid -> 'kingdom--phylum' (head two segments of the long name)."""
    longname = get_long_name(taxid, '', parent, rank_val, names)
    return '--'.join(longname.split('--')[:2])


def msmh_bucket(msmh_name, parent, rank_val, names):
    """MSMH_OUT name -> canonical 'kingdom--phylum' bucket."""
    taxid = msmh_taxid(msmh_name)
    if taxid is None:
        return ''
    return canonical_bucket(taxid, parent, rank_val, names)
