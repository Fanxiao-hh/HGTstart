"""Read authoritative, deduplicated subdb triplets; never restore pruned data.

Optional disposable annotation indexes live under idx/subdb_lookup. They contain
identifiers and relative file locations only, never a second sequence database.
"""
import csv
from functools import lru_cache
import errno
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import sqlite3
import tempfile

POLICY = 'primary-subdb-v1'

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def identifier(name):
    """Return exact accession+taxid and optional explicitly tagged source nid."""
    body, sep, taxid = name.rpartition('@@')
    if not sep or not taxid.isdigit():
        return None
    explicit = re.search(r'__ref_(n_\d+)(?:_[0-9a-f]{16})?$', body)
    nid = explicit.group(1) + '@@' + taxid if explicit else None
    body = re.sub(r'__ref_.*$', '', body)
    raw_nid = re.search(r'--[^.]+\.(n_\d+)$', body)
    if raw_nid:
        return raw_nid.group(1), taxid, raw_nid.group(1)+'@@'+taxid
    body = re.sub(r'\.n_\d+$', '', body)
    tail = body.split('--')[-1]
    # The species/accession separator precedes an accession which may contain
    # dots (including its version); do not strip the version.
    accession = tail.split('.', 1)[1] if '.' in tail else tail
    if not accession:
        return None
    return accession, taxid, nid

def fasta(path, wanted):
    out = {}; key = None
    if not Path(path).is_file():
        return out
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith('>'):
                value = line[1:].split()[0]
                key = value if value in wanted else None
                if key:
                    if key in out:
                        raise ValueError('Duplicate FASTA identifier: ' + key)
                    out[key] = ''
            elif key:
                out[key] += ''.join(line.split()).upper()
    return out

@lru_cache(maxsize=4)
def _taxonomy(path):
    from lib.taxonomy_naming import load_taxdump
    return load_taxdump(path)

def buckets(db, name):
    root = Path(db)/'subdb'
    if not root.is_dir():
        raise FileNotFoundError('Authoritative subdb missing: ' + str(root))
    bits = name.split('--')
    if len(bits) < 3:
        return []
    phyla = {bits[1]}
    try:
        from lib.taxonomy_naming import load_taxdump, msmh_bucket
        taxdir = Path(db)/'routinedatabase/taxdump'
        if taxdir.is_dir():
            parent, rank, names = _taxonomy(str(taxdir))
            bucket = msmh_bucket(name, parent, rank, names)
            if bucket and '--' in bucket:
                phyla.add(bucket.split('--')[1])
    except ImportError:
        pass
    # Exact accession AND taxid must match later. Phylum aliases only narrow I/O.
    return sorted(p for p in root.iterdir() if p.is_dir() and
                  '--' in p.name and p.name.split('--')[1] in phyla)

def fingerprint(db, bucket):
    manifest = Path(db)/'ex_dataset_manifest.json'
    directories = [bucket] + sorted(p for p in bucket.iterdir() if p.is_dir())
    return json.dumps(dict(policy=POLICY, manifest=sha(manifest) if manifest.is_file() else None,
        directories=[(str(p.relative_to(db)), p.stat().st_mtime_ns) for p in directories]), sort_keys=True)

def annotations(db, bucket):
    for kind in ('hog', 'pfam', 'vog'):
        folder = bucket/kind
        if not folder.is_dir():
            continue
        for path in folder.glob('*.annot'):
            raw = path.read_bytes(); digest = hashlib.sha256(raw).hexdigest()
            for row in csv.reader(raw.decode('utf-8', errors='replace').splitlines(), delimiter='\t'):
                if len(row) < 2:
                    raise ValueError('Malformed subdb annotation: ' + str(path))
                key = identifier(row[1])
                if key:
                    yield (*key[:2], row[0], row[1], str(path.relative_to(db)), digest)

def _index(db, bucket):
    """Build atomically under a file lock; one CPU, no nested thread pool."""
    folder = Path(db)/'idx/subdb_lookup'
    folder.mkdir(parents=True, exist_ok=True)
    path = folder/(bucket.name + '.sqlite')
    token = fingerprint(db, bucket)
    with (folder/(bucket.name + '.lock')).open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if path.exists():
            con = sqlite3.connect('file:' + str(path) + '?mode=ro', uri=True)
            try:
                if con.execute('select token from metadata').fetchone()[0] == token:
                    return path
            finally:
                con.close()
        fd, temporary = tempfile.mkstemp(prefix='.'+bucket.name+'.', dir=folder)
        os.close(fd)
        try:
            con = sqlite3.connect(temporary)
            con.execute('create table records(accession text,taxid text,nid text,name text,path text,sha text)')
            con.executemany('insert into records values(?,?,?,?,?,?)', annotations(db, bucket))
            con.execute('create index identity on records(accession,taxid)')
            con.execute('create table metadata(token text)')
            if fingerprint(db, bucket) != token:
                raise ValueError('Subdb changed during indexing')
            con.execute('insert into metadata values(?)', (token,)); con.commit(); con.close()
            os.replace(temporary, path)
        finally:
            if os.path.exists(temporary):
                os.unlink(temporary)
    return path

def lookup(db, requested):
    """Resolve names in batches, reject ambiguity; absent means absent in thin."""
    db = Path(db); requested = list(dict.fromkeys(requested)); candidates = {n: [] for n in requested}
    groups = {}
    for name in requested:
        if identifier(name):
            for bucket in buckets(db, name):
                groups.setdefault(bucket, []).append(name)
    for bucket, names in groups.items():
        try:
            index = _index(db, bucket)
        except OSError as error:
            if error.errno not in (errno.EACCES, errno.EROFS):raise
            # A read-only database remains usable without building an index.
            wanted = {identifier(n)[:2] for n in names}; rows = {}
            wanted_nids = {identifier(n)[2] for n in names if re.fullmatch(r'n_\d+',identifier(n)[0])}
            for row in annotations(db, bucket):
                if row[:2] in wanted:
                    rows.setdefault(row[:2], []).append(row)
                if row[2] in wanted_nids:
                    rows.setdefault((row[2].split('@@')[0],row[1]),[]).append(row)
            for name in names:
                candidates[name].extend(rows.get(identifier(name)[:2], []))
        else:
            con = sqlite3.connect('file:' + str(index) + '?mode=ro', uri=True)
            try:
                for name in names:
                    key=identifier(name)
                    if re.fullmatch(r'n_\d+',key[0]):
                        found=con.execute('select * from records where nid=? and taxid=?',(key[2],key[1])).fetchall()
                    else:
                        found=con.execute('select * from records where accession=? and taxid=?',key[:2]).fetchall()
                    candidates[name].extend(found)
            finally:
                con.close()
    result = {}; verified_annotations = set(); sequences = {}
    from lib.reference_sequences import translation_tables
    for name, rows in candidates.items():
        options = {}; explicit = identifier(name)[2] if identifier(name) else None
        for accession, taxid, nid, label, rel, checksum in rows:
            if explicit and nid != explicit:
                continue
            annot = db/rel
            if annot not in verified_annotations:
                if sha(annot) != checksum:
                    raise ValueError('Stale subdb annotation index; rebuild idx/subdb_lookup: ' + str(annot))
                verified_annotations.add(annot)
            protein_path, cds_path = annot.with_suffix('.fasta'), annot.with_suffix('.cds')
            pair = (str(annot), nid)
            if pair not in sequences:
                sequences[pair] = (fasta(protein_path, {nid}).get(nid, ''), fasta(cds_path, {nid}).get(nid, ''))
            protein, dna = sequences[pair]
            if not protein:
                raise ValueError('Subdb annotation has no matching protein: ' + str(annot) + '#' + nid)
            codes = translation_tables(protein, dna) if dna else []
            cds = dna if codes else ''
            record = dict(name=name, source_name=label, nid=nid, status='verified', protein=protein, cds=cds,
                protein_sha256=hashlib.sha256(protein.encode()).hexdigest(), cds_sha256=hashlib.sha256(cds.encode()).hexdigest(),
                cds_status='translation_verified' if codes else 'protein_cds_mismatch' if dna else 'cds_absent_in_primary_subdb',
                translation_tables_matching=codes, source_pep=str(protein_path), source_cds=str(cds_path),
                authority=POLICY, identity_evidence='exact_accession_taxid_and_same_nid_in_primary_triplet')
            options[(protein, dna)] = record
        if len(options) > 1:
            raise ValueError('Ambiguous primary subdb sequence identity: ' + name)
        if options:
            result[name] = next(iter(options.values()))
    return result
