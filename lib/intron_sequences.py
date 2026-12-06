"""Exact accession/nid lookup of intron records, independent of protein storage."""
from collections import defaultdict
import gzip
from pathlib import Path
from lib.subdb_sequences import identifier


def lookup(db, requested):
    requested = list(dict.fromkeys(requested))
    root = Path(db)/'intron'
    if not root.is_dir():
        return {}
    mapping, sequences = root/'nid2geneid.tsv.gz', root/'intron.fa.gz'
    if not mapping.is_file() or not sequences.is_file():
        raise FileNotFoundError('Incomplete intron database: ' + str(root))
    by_nid = defaultdict(set); by_accession = defaultdict(set)
    for name in requested:
        if name.startswith('n_'):
            by_nid[name.split('@@')[0]].add(name)
        else:
            key = identifier(name)
            if key:
                by_accession[key[0]].add(name)
    gene_to_requests = defaultdict(set)
    for acc, reqs in by_accession.items():
        if acc:
            gene_to_requests[acc].update(reqs)
    with gzip.open(mapping, 'rt') as stream:
        for line in stream:
            row = line.rstrip('\n').split('\t')
            if len(row) < 2:
                raise ValueError('Malformed intron nid/accession mapping')
            nid, accession = row[:2]
            if nid == 'nid' and accession == 'geneid':
                continue
            gene_to_requests[accession].update(by_nid.get(nid.split('@@')[0], ()))
            gene_to_requests[accession].update(by_accession.get(accession, ()))
            if not gene_to_requests[accession]:
                del gene_to_requests[accession]
    if not gene_to_requests:
        return {}
    result = {n: {} for names in gene_to_requests.values() for n in names}
    conflicted = set()
    header = None; targets = (); parts = []
    def flush():
        if not targets:
            return
        seq = ''.join(parts).upper()
        if not seq or set(seq)-set('ACGTRYSWKMBDHVN'):
            raise ValueError('Invalid intron sequence: ' + str(header))
        for name in targets:
            if (name, header) in conflicted:
                continue
            if header in result[name] and result[name][header] != seq:
                conflicted.add((name, header))
                result[name].pop(header, None)
                continue
            result[name][header] = seq
    with gzip.open(sequences, 'rt') as stream:
        for line in stream:
            if line.startswith('>'):
                flush(); header = line[1:].split()[0]; parts = []
                gene = header[len('intron-'):].rpartition('-')[0] if header.startswith('intron-') else ''
                targets = gene_to_requests.get(gene, ())
            elif targets:
                parts.append(''.join(line.split()))
        flush()
    # Unmapped/empty records remain missing evidence, never a certified zero.
    return {name: list(records.values()) for name, records in result.items() if records}
