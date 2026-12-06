"""Protein-only references retained in the verified EX portion of the thin database.

EX representatives need not have an HOG/Pfam/VOG primary triplet. They may support
protein comparisons, but never authorize inventing or restoring a CDS.
"""
from functools import lru_cache
import gzip, hashlib, json, re
from pathlib import Path


@lru_cache(maxsize=4)
def _taxdump_cached(taxdir_str):
    try:
        from lib.taxonomy_naming import load_taxdump
    except ImportError:
        from taxonomy_naming import load_taxdump
    return load_taxdump(taxdir_str)


def _candidate_ex_buckets(db, name, buckets):
    bits = name.split('--')
    exact = '--'.join(bits[:2])
    if exact in buckets:
        return [exact]
    cands = []
    phyla = set()
    if len(bits) >= 3 and bits[1] and bits[1] != 'NA':
        phyla.add(bits[1])
    taxdir = Path(db) / 'routinedatabase/taxdump'
    if taxdir.is_dir():
        try:
            try:
                from lib.taxonomy_naming import msmh_bucket
            except ImportError:
                from taxonomy_naming import msmh_bucket
            parent, rank, names = _taxdump_cached(str(taxdir))
            mb = msmh_bucket(name, parent, rank, names)
            if mb in buckets:
                cands.append(mb)
            if mb and '--' in mb:
                mp = mb.split('--', 1)[1]
                if mp and mp != 'NA':
                    phyla.add(mp)
        except Exception:
            pass
    for b in buckets:
        if '--' in b and b.split('--', 1)[1] in phyla and b not in cands:
            cands.append(b)
    return cands


def _scan_ex_bucket(db, bucket, meta, requested, out):
    path = db / 'exclude/subdb' / ('sub_' + bucket + '.faa')
    if not path.is_file():
        raise FileNotFoundError(path)
    h = hashlib.sha256()
    found = {}
    wanted = set(requested.values())
    key = None
    size = 0
    with path.open('rb') as f:
        for raw in f:
            h.update(raw)
            size += len(raw)
            if raw.startswith(b'>'):
                value = raw[1:].split()[0].decode()
                key = value if value in wanted else None
                if key:
                    if key in found:
                        raise ValueError('Duplicate EX reference identifier: ' + key)
                    found[key] = ''
            elif key:
                found[key] += b''.join(raw.split()).decode().upper()
    if size != meta['bytes'] or h.hexdigest() != meta['sha256']:
        raise ValueError('EX reference bucket checksum mismatch: ' + str(path))
    for name, nid in requested.items():
        if nid not in found:
            continue
        protein = found[nid]
        if not protein:
            raise ValueError('Empty EX reference protein: ' + nid)
        out[name] = dict(
            name=name,
            source_name=name,
            nid=nid,
            status='verified',
            protein=protein,
            cds='',
            protein_sha256=hashlib.sha256(protein.encode()).hexdigest(),
            cds_sha256=hashlib.sha256(b'').hexdigest(),
            cds_status='no_primary_triplet_for_verified_ex_protein',
            translation_tables_matching=[],
            source_pep=str(path),
            source_pep_sha256=h.hexdigest(),
            source_cds=None,
            authority='verified-thin-ex-protein-v1',
            identity_evidence='exact_nid_taxid_and_manifest_verified_EX_bucket',
        )


def lookup(db, names):
    db = Path(db)
    manifest = db / 'ex_dataset_manifest.json'
    if not manifest.is_file():
        return {}
    m = json.loads(manifest.read_text())
    if m.get('status') != 'complete':
        raise ValueError('Incomplete EX manifest')
    buckets = {r['bucket']: r for r in m['buckets']}
    groups = {}
    wanted_nids = {}
    for name in names:
        match = re.search(r'(?:\.|__ref_)(n_\d+)(?:_[0-9a-f]{16})?@@(\d+)$', name)
        if not match:
            continue
        nid = match[1] + '@@' + match[2]
        wanted_nids[name] = nid
        for bucket in _candidate_ex_buckets(db, name, buckets):
            groups.setdefault(bucket, {})[name] = nid
    out = {}
    for bucket, requested in groups.items():
        pending = {nm: nid for nm, nid in requested.items() if nm not in out}
        if not pending:
            continue
        _scan_ex_bucket(db, bucket, buckets[bucket]['files']['representatives.faa'], pending, out)

    # Fallback via exclude/subdb/nid2bucket.tsv.gz for any remaining unresolved nids (e.g. NA--NA / Eukaryota--NA)
    remaining = {nm: nid for nm, nid in wanted_nids.items() if nm not in out}
    nid2b_gz = db / 'exclude/subdb/nid2bucket.tsv.gz'
    if remaining and nid2b_gz.is_file():
        rev = {}
        for nm, nid in remaining.items():
            rev.setdefault(nid, []).append(nm)
        extra_groups = {}
        with gzip.open(nid2b_gz, 'rt') as gz:
            for line in gz:
                parts = line.rstrip('\n').split('\t')
                if len(parts) >= 2 and parts[0] in rev:
                    bname = parts[1].removesuffix('.pep.gz').removesuffix('.faa')
                    if bname.startswith('sub_'):
                        bname = bname[4:]
                    if bname in buckets:
                        for nm in rev.pop(parts[0]):
                            extra_groups.setdefault(bname, {})[nm] = parts[0]
                        if not rev:
                            break
        for bucket, requested in extra_groups.items():
            pending = {nm: nid for nm, nid in requested.items() if nm not in out}
            if pending:
                _scan_ex_bucket(db, bucket, buckets[bucket]['files']['representatives.faa'], pending, out)
    return out
