#!/usr/bin/env python3
"""Join numeric 80% and global 30% clusters; count original genes, not names."""
import argparse
import array
import json
from pathlib import Path
from mmseqs_records import MMseqsData, fasta_records
import sys
import time


def load(path):
    a=array.array('I');a.frombytes(path.read_bytes())
    if sys.byteorder!='little':a.byteswap()
    return a


def save(path,a):
    if sys.byteorder!='little':a.byteswap()
    with path.open('wb') as f:a.tofile(f)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('work',type=Path);ap.add_argument('--minimum',type=int,default=5)
    args=ap.parse_args();w=args.work;g=w/'global';out=w/'production_family_map';out.mkdir(exist_ok=True)
    if (out/'done').exists():print((out/'report.json').read_text());return
    start=time.monotonic()
    reader=MMseqsData
    records=fasta_records
    buckets=sorted(p.parent.name for p in (w/'dedup80').glob('*/reps80.faa'))
    weights=array.array('I');meta=[]
    with reader(g/'reps80') as data,(g/'reps80.index').open() as idx,(g/'reps80.lookup').open() as lookup:
        for bucket_number,b in enumerate(buckets):
            p=w/'numeric80'/b
            if not (p/'done').exists():raise ValueError('Unverified bucket '+b)
            parents=load(p/'raw_to_rep.u32');reps=load(p/'representative_source_keys.u32')
            sizes=array.array('I',[0])*len(parents)
            for rep in parents:sizes[rep]+=1
            first=len(weights);n=0
            for header,sequence in records(w/'dedup80'/b/'reps80.faa'):
                key,offset,length=map(int,next(idx).split());look=next(lookup).split()
                if key!=len(weights) or int(look[0])!=key or int(look[-1])!=bucket_number:
                    raise ValueError('Global ordering/source mismatch: '+b)
                if data[offset:offset+length].rstrip(b'\x00\n')!=sequence:
                    raise ValueError('Global representative sequence differs: '+b)
                weights.append(sizes[reps[n]]);n+=1
            if n!=len(reps):raise ValueError('Representative count mismatch')
            meta.append(dict(bucket=b,global_start=first,representatives=n,raw_records=len(parents)))
            print('VERIFIED',b,n,flush=True)
        if next(idx,None) is not None or next(lookup,None) is not None:raise ValueError('Unexpected global trailing records')
    sentinel=2**32-1;family=array.array('I',[sentinel])*len(weights)
    rawcounts=array.array('I',[0])*len(weights);nclusters=0
    with reader(g/'cluster30') as data,(g/'cluster30.index').open() as idx:
        for line in idx:
            rep,offset,length=map(int,line.split());nclusters+=1
            for row in data[offset:offset+length].rstrip(b'\x00\n').splitlines():
                k=int(row.split()[0])
                if family[k]!=sentinel:raise ValueError('Duplicate global member')
                family[k]=rep;rawcounts[rep]+=weights[k]
            if family[rep]!=rep:raise ValueError('Global representative missing from own cluster')
    if sentinel in family:raise ValueError('Incomplete global clustering')
    save(out/'global_rep_family.u32',family);save(out/'family_raw_counts.u32',rawcounts)
    recovered=0;rawtotal=0;qualified=sum(n>=args.minimum for n in rawcounts)
    for m in meta:
        b=m['bucket'];p=w/'numeric80'/b;parents=load(p/'raw_to_rep.u32');reps=load(p/'representative_source_keys.u32')
        byrep=array.array('I',[0])*len(parents)
        for j,rep in enumerate(reps):
            fam=family[m['global_start']+j]
            if rawcounts[fam]>=args.minimum:byrep[rep]=fam+1
        rawfamily=array.array('I',(byrep[rep] for rep in parents))
        dest=out/b;dest.mkdir(exist_ok=True);save(dest/'raw_family.u32',rawfamily)
        m['recovered_raw']=sum(bool(x) for x in rawfamily);m['residual_raw']=len(rawfamily)-m['recovered_raw']
        recovered+=m['recovered_raw'];rawtotal+=len(rawfamily)
    if rawtotal!=sum(weights):raise ValueError('Raw conservation failed')
    result=dict(schema=1,minimum_original_genes=args.minimum,raw_records=rawtotal,
                representatives=len(weights),global_families=nclusters,qualified_families=qualified,
                recovered_raw=recovered,residual_raw=rawtotal-recovered,
                recovered_fraction=recovered/rawtotal,buckets=meta,wall_s=time.monotonic()-start)
    (out/'report.json').write_text(json.dumps(result,indent=2)+'\n');(out/'done').touch()
    print(json.dumps({k:v for k,v in result.items() if k!='buckets'},indent=2),flush=True)


if __name__=='__main__':main()
