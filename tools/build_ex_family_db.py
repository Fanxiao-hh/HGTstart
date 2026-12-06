#!/usr/bin/env python3
"""Publish a record-preserving EX family database from validated numeric maps.

The search view retains each original phylum's complete target population.
Recovered and residual FASTAs are disjoint views, never header-based joins.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lib"))
from vendor_tools import find_tool as bundled_tool
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
from mmseqs_records import MMseqsData
import sqlite3
import subprocess
import time
import uuid
from ex_family_global import load


def atomic_json(path, value):
    tmp=path.with_name(path.name+'.tmp')
    tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)


def initialize(args):
    out=args.output
    if out.resolve()==args.original.resolve():raise ValueError('Output is the original DB')
    out.mkdir(parents=True,exist_ok=True)
    manifest=out/'ex_family_manifest.json'
    if manifest.exists():
        m=json.loads(manifest.read_text())
        if m['original']!=str(args.original.resolve()):raise ValueError('Original DB changed')
        return
    for name in ('subdb','idx','routinedatabase'):
        dest=out/name
        if dest.exists() or dest.is_symlink():raise ValueError('Unexpected existing path '+str(dest))
        dest.symlink_to((args.original/name).resolve(),target_is_directory=True)
    for name in ('search/subdb','recovered/subdb','exclude/subdb','mapping','build_reports'):
        (out/name).mkdir(parents=True,exist_ok=True)
    atomic_json(manifest,dict(schema=1,status='building',database_id=str(uuid.uuid4()),
        nid_namespace=str(uuid.uuid4().int),original=str(args.original.resolve()),
        family_minimum_original_genes=5,identity=0.3,coverage=0.8,cov_mode=0,
        search_view='search/subdb',family_mapping='mapping',
        route='batch selected-sst full phylum search, cached before grouping',
        note='Recovered/residual partition by numeric source key. Original assets are read-only links.'))


def build_bucket(args):
    w=args.work;out=args.output;m=json.loads((out/'ex_family_manifest.json').read_text())
    if m['status']!='building':raise ValueError('Refuse changes to a published DB')
    family_report=json.loads((w/'production_family_map/report.json').read_text())
    rows=family_report['buckets'];bi=args.index-1
    if not 0<=bi<len(rows):raise ValueError('Invalid bucket index')
    meta=rows[bi];b=meta['bucket'];report=out/'build_reports'/('%03d.json'%args.index)
    done=report.with_suffix('.done')
    if done.exists():print(report.read_text());return
    start=time.monotonic();rawfam=load(w/'production_family_map'/b/'raw_family.u32')
    src=Path(json.loads((w/'numeric80'/b/'report.json').read_text())['source_prefix'])
    reader=MMseqsData
    paths={k:out/k/'subdb'/('sub_'+b+'.faa') for k in ('search','recovered','exclude')}
    mapping=out/'mapping'/(b+'.sqlite')
    mapping.unlink(missing_ok=True)
    conn=sqlite3.connect(mapping)
    conn.execute('PRAGMA journal_mode=OFF');conn.execute('PRAGMA synchronous=OFF')
    conn.execute('CREATE TABLE records(nid TEXT PRIMARY KEY, family INTEGER NOT NULL, taxid TEXT NOT NULL, source_key INTEGER UNIQUE, original_header TEXT NOT NULL, sha256 TEXT NOT NULL, offset INTEGER NOT NULL, length INTEGER NOT NULL)')
    handles={k:p.open('wb') for k,p in paths.items()};counts={'search':0,'recovered':0,'exclude':0}
    residues=0;digest=hashlib.sha256();pending=[]
    try:
        with reader(src) as seqs,reader(Path(str(src)+'_h')) as heads,Path(str(src)+'.index').open() as si,Path(str(src)+'_h.index').open() as hi:
            for line in si:
                key,off,size=map(int,line.split());hkey,hoff,hsize=map(int,next(hi).split())
                if key!=counts['search'] or key!=hkey:raise ValueError('Source key mismatch')
                seq=seqs[off:off+size].rstrip(b'\n\x00');header=heads[hoff:hoff+hsize].rstrip(b'\n\x00').decode()
                tax=re.search(r'@@(\d+)(?:\s|$)',header)
                if not tax:raise ValueError('Missing taxid: '+header)
                taxid=tax.group(1);nid='n_%s%03d%012d@@%s'%(m['nid_namespace'],bi,key,taxid)
                seqhash=hashlib.sha256(seq).hexdigest();family=int(rawfam[key]);pool='recovered' if family else 'exclude'
                record=b'>'+nid.encode()+b'\n'+seq+b'\n';offset=handles['search'].tell()
                handles['search'].write(record);handles[pool].write(record)
                counts['search']+=1;counts[pool]+=1;residues+=len(seq)
                digest.update(str(key).encode()+b'\t'+seq+b'\n')
                pending.append((nid,family,taxid,key,header,seqhash,offset,len(record)))
                if len(pending)>=10000:
                    conn.executemany('INSERT INTO records VALUES (?,?,?,?,?,?,?,?)',pending);pending.clear();conn.commit()
            if next(hi,None) is not None:raise ValueError('Extra header records')
        conn.executemany('INSERT INTO records VALUES (?,?,?,?,?,?,?,?)',pending)
        conn.execute('CREATE INDEX family_idx ON records(family)');conn.commit()
    finally:
        for h in handles.values():h.close()
        conn.close()
    if counts!={'search':meta['raw_records'],'recovered':meta['recovered_raw'],'exclude':meta['residual_raw']}:
        raise ValueError('Partition does not conserve source records')
    # Both formal engines use exactly the same uniquely identified full phylum.
    with (out/'build_reports'/('%03d.index.log'%args.index)).open('w') as log:
        subprocess.run([args.diamond,'makedb','--in',str(paths['search']),'-d',str(paths['search']),'-p',str(args.threads)],stdout=log,stderr=subprocess.STDOUT,check=True)
        mm=str(paths['search'])+'.mmseqs'
        # createdb is sufficient for the application's ungapped formal MMseqs route.
        # It avoids duplicating a large k-mer index the route does not consume.
        if not Path(mm+'.dbtype').exists():
            subprocess.run([args.mmseqs,'createdb',str(paths['search']),mm,'--shuffle','0','-v','1'],stdout=log,stderr=subprocess.STDOUT,check=True)
    atomic_json(report,dict(bucket=b,index=args.index,counts=counts,residues=residues,
        raw_record_sha256=digest.hexdigest(),source=str(src),wall_s=time.monotonic()-start,
        sequence_mapping='source numeric key + sequence SHA256 + taxid; no header deduplication'))
    done.touch();print(report.read_text(),flush=True)


def finalize(args):
    out=args.output;family=json.loads((args.work/'production_family_map/report.json').read_text())
    manifest=out/'ex_family_manifest.json';m=json.loads(manifest.read_text())
    if m['status']=='ready':print(manifest.read_text());return
    reports=[]
    for i,b in enumerate(family['buckets'],1):
        p=out/'build_reports'/('%03d.json'%i)
        if not p.with_suffix('.done').exists():raise ValueError('Bucket incomplete: '+b['bucket'])
        r=json.loads(p.read_text())
        if r['bucket']!=b['bucket']:raise ValueError('Bucket identity mismatch')
        for ext in ('.dmnd','.mmseqs.dbtype','.mmseqs.index'):
            f=out/'search/subdb'/('sub_'+b['bucket']+'.faa'+ext)
            if not f.is_file() or not f.stat().st_size:raise ValueError('Missing index '+str(f))
        base=out/'search/subdb'/('sub_'+b['bucket']+'.faa')
        with Path(str(base)+'.mmseqs.index').open() as stream:
            indexed=sum(1 for _ in stream)
        if indexed!=r['counts']['search']:raise ValueError('MMseqs record count differs')
        info=subprocess.run([args.diamond,'dbinfo','-d',str(base)+'.dmnd'],capture_output=True,text=True,check=True)
        seqnum=re.search(r'(?:Sequences|Number of sequences)\s*[:=]?\s+(\d+)',info.stdout+info.stderr,re.I)
        if not seqnum or int(seqnum.group(1))!=r['counts']['search']:
            raise ValueError('DIAMOND record count differs: '+info.stdout+info.stderr)
        with sqlite3.connect((out/'mapping'/(b['bucket']+'.sqlite')).resolve().as_uri()+'?mode=ro',uri=True) as con:
            n=con.execute('SELECT COUNT(*) FROM records').fetchone()[0]
            nr=con.execute('SELECT COUNT(*) FROM records WHERE family>0').fetchone()[0]
        if n!=r['counts']['search'] or nr!=r['counts']['recovered']:
            raise ValueError('Mapping record count differs')
        reports.append(r)
    for pool in ('search','recovered','exclude'):
        text=''.join('%s\t%d\n'%(r['bucket'],r['counts'][pool]) for r in reports if r['counts'][pool])
        (out/pool/'subdb/subdb_list.txt').write_text(text)
    total=sum(r['counts']['search'] for r in reports)
    if total!=family['raw_records']:raise ValueError('Total conservation failed')
    m.update(status='ready',counts={k:sum(r['counts'][k] for r in reports) for k in ('search','recovered','exclude')},
        qualified_families=family['qualified_families'],buckets=len(reports),
        source_conserved=True,ready_time=time.strftime('%Y-%m-%dT%H:%M:%S%z'))
    atomic_json(manifest,m);print(manifest.read_text())


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action',choices=['init','bucket','finalize']);ap.add_argument('--work',type=Path,required=True)
    ap.add_argument('--original',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--index',type=int,default=int(os.environ.get('LSB_JOBINDEX','0')))
    ap.add_argument('--threads',type=int,default=6);ap.add_argument('--diamond',default='diamond');ap.add_argument('--mmseqs',default='mmseqs')
    args=ap.parse_args()
    for tool_name in ("mmseqs", "diamond", "hmmpress", "hmmbuild"):
        if hasattr(args,tool_name):setattr(args,tool_name,bundled_tool(getattr(args,tool_name)))
    {'init':initialize,'bucket':build_bucket,'finalize':finalize}[args.action](args)


if __name__=='__main__':main()
