"""Comparison cohorts follow the outside homolog (`MSMH_OUT`), independently of direction.

`MSMH_OUT` is strictly the true outgroup/foreign-side homolog representative (`MSMH_IN` is
never mixed in or used as a fallback).
"""
import csv
import hashlib
import json
import os
import re
from pathlib import Path

try:
    from .taxonomy_canonical import domain_cohort_of_leaf
except ImportError:
    from taxonomy_canonical import domain_cohort_of_leaf

EMPTY = {'', 'NA', 'N/A', '.'}


def read_info(path):
    with open(path) as f:
        return [{k.lstrip('#'): v for k, v in r.items()} for r in csv.DictReader(f, delimiter='\t')]


def outside_names(row):
    """Strictly return true outgroup homologs from `MSMH_OUT` (never `MSMH_IN`)."""
    raw = row.get('MSMH_OUT') if 'MSMH_OUT' in row else row.get('MMSH_OUT', '')
    return list(dict.fromkeys(n.strip() for n in str(raw or '').split(',') if n.strip() not in EMPTY))


def source_class(row):
    classes = set()
    for name in outside_names(row):
        classes.add(domain_cohort_of_leaf(name))
    return next(iter(classes)) if len(classes) == 1 else 'hgt'


def classifications(info):
    return {r['Shortname']: source_class(r) for r in read_info(info)}


def representatives(info):
    """Preserve the explicit first outside homolog (`MSMH_OUT` only; never `MSMH_IN`)."""
    return {r['Shortname']: outside_names(r)[0] for r in read_info(info) if outside_names(r)}


def eukaryotic_representatives(info):
    """Return `{Shortname: MSMH_OUT}` strictly restricted to eukaryotic-origin HGTs (`eukhgt`)."""
    out = {}
    for r in read_info(info):
        names = outside_names(r)
        if names and source_class(r) == 'eukhgt':
            out[r['Shortname']] = names[0]
    return out


def canonical_name(name):
    cleaned = re.sub(r'\.n_\d+(?=@@)', '', name)
    for src, dst in (
        ('Archaeplastida.Viridiplantae--', 'Viridiplantae--'),
        ('Archaeplastida.Rhodophyta--', 'Rhodophyta--'),
        ('Archaeplastida--Glaucophyta--', 'Glaucophyta--Glaucophyta--'),
        ('Opisthokonta.Metazoa--', 'Metazoa--'),
        ('Opisthokonta.Fungi--', 'Fungi--'),
    ):
        cleaned = cleaned.replace(src, dst)
    return cleaned


def sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def registered_sequences(dbpath, names):
    """Read exact requested records prepared from the authoritative main subdb.

    Legacy database-wide reference caches cannot override a deduplicated subdb.
    A species/taxid alone never identifies a gene.
    """
    from lib.subdb_sequences import POLICY, identifier
    names = list(dict.fromkeys(names))
    result = {}
    value = os.environ.get('HGTSTART_REFERENCE_REGISTRY')
    if not value:
        return result
    path = Path(value)
    if not path.is_file():
        return result
    reg = json.loads(path.read_text())
    if reg.get('authority') != POLICY:
        return result
    manifest = Path(dbpath) / 'ex_dataset_manifest.json'
    if reg.get('database_manifest_sha256') and hashlib.sha256(manifest.read_bytes()).hexdigest() != reg['database_manifest_sha256']:
        raise ValueError('Reference-sequence registry belongs to a different database')
    records = Path(reg['records'])
    records = records if records.is_absolute() else path.parent / records
    blob = records.read_bytes()
    if hashlib.sha256(blob).hexdigest() != reg['records_sha256']:
        raise ValueError('Reference-sequence registry checksum mismatch')
    data = json.loads(blob)
    for name in names:
        r = data.get(name)
        if r is None:
            continue
        source_ok = (
            r.get('authority') == POLICY
            and identifier(r.get('source_name', ''))
            and identifier(r.get('source_name', ''))[:2] == identifier(name)[:2]
        )
        key = identifier(name)
        if r.get('authority') == POLICY and key and re.fullmatch(r'n_\d+', key[0]):
            source_ok = (
                r.get('nid') == key[2]
                and identifier(r.get('source_name', ''))
                and identifier(r['source_name'])[1] == key[1]
            )
        if r.get('authority') == 'verified-thin-ex-protein-v1':
            source_ok = (
                r.get('source_name') == name
                and not r.get('cds')
                and r.get('source_cds') is None
                and r.get('identity_evidence') == 'exact_nid_taxid_and_manifest_verified_EX_bucket'
                and r.get('cds_status') == 'no_primary_triplet_for_verified_ex_protein'
            )
        if r.get('name') != name or not source_ok:
            raise ValueError('Reference-sequence identity mismatch: ' + name)
        if sha(r['protein']) != r['protein_sha256'] or sha(r['cds']) != r['cds_sha256']:
            raise ValueError('Reference-sequence checksum mismatch: ' + name)
        if r.get('status') == 'verified':
            result[name] = dict(r)
    return result
