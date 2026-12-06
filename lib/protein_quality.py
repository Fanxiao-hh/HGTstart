"""Auditable protein exclusions; genomic coordinates are never edited."""
import hashlib
import json
import os
from pathlib import Path
import uuid

POLICY = 'protein-min40-homopolymer-v1'

def sha(data):
    return hashlib.sha256(data).hexdigest()

def reason(sequence, homopolymer=False):
    residues = ''.join(sequence.split()).rstrip('*').upper()
    if len(residues) < 40:
        return 'protein_shorter_than_40aa'
    if homopolymer and len(set(residues)) == 1:
        return 'homopolymer_uninformative'
    return None

def record(identity, sequence, why, **fields):
    return dict(id=identity, length_aa=len(''.join(sequence.split()).rstrip('*')),
                sequence_sha256=sha(sequence.encode()), reason=why, **fields)

def save(path, data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.new.'+uuid.uuid4().hex)
    tmp.write_text(json.dumps(data,sort_keys=True));tmp.replace(path)

def filter_queries(rows, roles, workdir=None):
    kept=[];excluded=[]
    for identity, sequence, owner in rows:
        why=reason(sequence)
        if why:excluded.append(record(identity,sequence,why,owner=owner,role=roles.get(identity,'TARGET')))
        else:kept.append((identity,sequence,owner))
    if workdir:
        save(Path(workdir)/'query_quality.json',dict(policy=POLICY,minimum_aa=40,
             input_count=len(rows),retained_count=len(kept),excluded=excluded,
             physical_loci_unchanged=True))
    if not kept:
        raise ValueError('No query proteins remain after the40aa filter; see query_quality.json')
    return kept

def fasta_records(path):
    records=[];header=None;parts=[]
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            if header is not None:records.append((header,''.join(parts)))
            header=line[1:];parts=[]
        elif line.strip():parts.append(line.strip())
    if header is not None:records.append((header,''.join(parts)))
    return records

def filter_pool(path, gid, members):
    path=Path(path);raw=path.read_bytes();records=fasta_records(path)
    excluded=[];kept=[]
    for header,sequence in records:
        why=reason(sequence,homopolymer=True)
        if why:excluded.append(record(header.split()[0],sequence,why))
        else:kept.append((header,sequence))
    if not excluded:return None
    original=path.with_name('round2.unfiltered.faa')
    if original.exists():raise ValueError('Pool quality attempt already exists: '+str(original))
    path.replace(original)
    path.write_text(''.join('>'+h+'\n'+s+'\n' for h,s in kept))
    evidence=dict(policy=POLICY,status='unassessed' if not kept else 'filtered',gid=gid,
        queries=list(members),input_count=len(records),sequence_count=len(kept),excluded=excluded,
        original_fasta_sha256=sha(raw),filtered_fasta_sha256=sha(path.read_bytes()))
    save(path.with_name('round2.quality.json'),evidence)
    return evidence

def validate_pool(path, gid, representative):
    path=Path(path);p=path.with_name('round2.quality.json')
    if not p.is_file():return None
    e=json.loads(p.read_text());original=path.with_name('round2.unfiltered.faa')
    if not (e['policy']==POLICY and e['gid']==gid and representative in e['queries']):raise ValueError('Pool quality identity mismatch')
    if not (e['original_fasta_sha256']==sha(original.read_bytes())):raise ValueError('Original pool checksum mismatch')
    if not (e['filtered_fasta_sha256']==sha(path.read_bytes())):raise ValueError('Filtered pool checksum mismatch')
    records=fasta_records(original);removed=[];kept=[]
    for h,s in records:
        why=reason(s,homopolymer=True)
        if why:removed.append(record(h.split()[0],s,why))
        else:kept.append((h,s))
    if not (removed==e['excluded'] and len(records)==e['input_count'] and len(kept)==e['sequence_count']):raise ValueError('Pool exclusion evidence mismatch')
    if not (fasta_records(path)==kept):raise ValueError('Filtered pool content mismatch')
    if not (e['status']==('unassessed' if not kept else 'filtered')):raise ValueError('Pool quality outcome mismatch')
    return e


class FlankEligibility:
    # Only proven short sequences (<40 aa) are skipped outward; missing IDs are audited separately.
    def __init__(self):
        self.lengths = {}
        self.excluded = {}
        self.missing = {}

    def _load(self, path):
        path = str(Path(path).resolve())
        if path not in self.lengths:
            lengths = {}
            for header, sequence in fasta_records(path):
                gene = header.split()[0]
                if gene in lengths:
                    raise ValueError('Duplicate flank protein ID in ' + path + ': ' + gene)
                lengths[gene] = len(''.join(sequence.split()).rstrip('*'))
            self.lengths[path] = lengths
        return path, self.lengths[path]

    def select(self, path, genes):
        path, lengths = self._load(path)
        accepted = []
        for gene in genes:
            if gene not in lengths:
                raise ValueError('Missing requested flank protein ' + gene + ' in ' + path)
            if lengths[gene] < 40:
                self.excluded[(path, gene)] = dict(proteome=path, id=gene, length_aa=lengths[gene],
                    reason='protein_shorter_than_40aa', counts_as_flank=False)
            else:
                accepted.append(gene)
        return accepted

    def inspect_locus(self, path, genes):
        path, lengths = self._load(path)
        accepted = []
        missing = []
        for gene in genes:
            if gene not in lengths:
                self.missing[(path, gene)] = dict(proteome=path, id=gene, length_aa=None,
                    reason='missing_from_input_fasta', counts_as_flank=None)
                missing.append(gene)
            elif lengths[gene] < 40:
                self.excluded[(path, gene)] = dict(proteome=path, id=gene, length_aa=lengths[gene],
                    reason='protein_shorter_than_40aa', counts_as_flank=False)
            else:
                accepted.append(gene)
        return accepted, missing
