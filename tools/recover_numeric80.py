#!/usr/bin/env python3
"""Restore raw-record cluster maps without joining ambiguous FASTA headers.

Outputs are build intermediates only; the source database is never modified.
Representative order and sequence bytes must match the earlier exported FASTA.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lib"))
from vendor_tools import find_tool as bundled_tool
import argparse
import array
import hashlib
import json
import os
from pathlib import Path
from mmseqs_records import MMseqsData
import subprocess
import sys
import time
from itertools import zip_longest


def fasta_records(path):
    header = None
    seq = []
    with path.open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if header is not None:
                    yield header, b''.join(seq)
                header = line[1:].strip()
                seq = []
            else:
                seq.append(line.strip())
    if header is not None:
        yield header, b''.join(seq)


def save_array(path, values):
    if sys.byteorder != 'little':
        values.byteswap()
    with path.open('wb') as f:
        values.tofile(f)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work',type=Path,required=True)
    ap.add_argument('--source-subdb',type=Path,required=True)
    ap.add_argument('--list',type=Path,required=True)
    ap.add_argument('--index',type=int,default=int(os.environ.get('LSB_JOBINDEX','0')))
    ap.add_argument('--threads',type=int,default=6)
    ap.add_argument('--mmseqs',required=True)
    args=ap.parse_args()
    for tool_name in ("mmseqs", "diamond", "hmmpress", "hmmbuild"):
        if hasattr(args,tool_name):setattr(args,tool_name,bundled_tool(getattr(args,tool_name)))
    rows=args.list.read_text().splitlines()
    if not 1 <= args.index <= len(rows):raise ValueError('Array index out of bounds')
    bucket,nraw=rows[args.index-1].split('\t')[:2];nraw=int(nraw)
    out=args.work/'numeric80'/bucket;out.mkdir(parents=True,exist_ok=True)
    if (out/'done').exists():
        print('Already complete',bucket);return
    start=time.monotonic()
    source=args.source_subdb/('sub_'+bucket+'.faa.mmseqs')
    reference=args.work/'dedup80'/bucket/'reps80.faa'
    reader=MMseqsData
    cluster=out/'clu80'
    reusable=args.work/'pilot'/bucket/'clu80'
    if Path(str(reusable)+'.dbtype').exists() and Path(str(reusable)+'.index').exists():
        cluster=reusable
    else:
        with (out/'linclust.log').open('w') as log:
            subprocess.run([args.mmseqs,'linclust',str(source),str(cluster),str(out/'tmp80'),
                            '--min-seq-id','0.8','-c','0.8','--cov-mode','0','--alignment-mode','3',
                            '--threads',str(args.threads),'-v','1'],stdout=log,stderr=subprocess.STDOUT,check=True)
    sentinel=2**32-1
    parents=array.array('I',[sentinel])*nraw
    offsets=array.array('Q');sizes=array.array('I')
    if parents.itemsize!=4 or offsets.itemsize!=8:raise RuntimeError('Unsupported array layout')
    with Path(str(source)+'.index').open() as index:
        for line in index:
            key,off,size=map(int,line.split())
            if key!=len(offsets):raise ValueError('Source keys are not dense and ordered')
            offsets.append(off);sizes.append(size)
    if len(offsets)!=nraw:raise ValueError('Source count mismatch')
    reps=array.array('I');nmember=0
    with reader(cluster) as data, Path(str(cluster)+'.index').open() as index:
        for line in index:
            rep,off,size=map(int,line.split())
            if not 0<=rep<nraw:raise ValueError('Invalid representative key')
            reps.append(rep)
            members=data[off:off+size].rstrip(b'\x00\n').splitlines()
            for member in members:
                key=int(member.split()[0])
                if not 0<=key<nraw or parents[key]!=sentinel:raise ValueError('Duplicate or invalid raw member')
                parents[key]=rep;nmember+=1
            if parents[rep]!=rep:raise ValueError('Cluster omits own representative')
    if nmember!=nraw or sentinel in parents:raise ValueError('Incomplete raw partition')
    # createsubdb/convert2fasta preserve selected source index order. Verify it
    # explicitly instead of inferring record identity from the FASTA name.
    digest=hashlib.sha256()
    with reader(source) as data:
        for rep,record in zip_longest(reps,fasta_records(reference)):
            if rep is None or record is None:raise ValueError('Representative count differs from old export')
            header,seq=record
            actual=data[offsets[rep]:offsets[rep]+sizes[rep]].rstrip(b'\x00\n')
            if actual!=seq:raise ValueError('Representative order/sequence mismatch at raw key %d'%rep)
            digest.update(str(rep).encode()+b'\t'+seq+b'\n')
    save_array(out/'raw_to_rep.u32',parents)
    save_array(out/'representative_source_keys.u32',reps)
    metadata=dict(bucket=bucket,raw_records=nraw,representatives=len(reps),
                  raw_partition_validated=True,representative_sequence_order_matches_old_export=True,
                  representative_record_digest=digest.hexdigest(),cluster_prefix=str(cluster),
                  source_prefix=str(source),wall_s=time.monotonic()-start,
                  note='Numeric raw source keys; no joins or deduplication by ambiguous headers.')
    (out/'report.json').write_text(json.dumps(metadata,indent=2)+'\n')
    (out/'done').touch()
    print(json.dumps(metadata),flush=True)


if __name__=='__main__':
    main()
