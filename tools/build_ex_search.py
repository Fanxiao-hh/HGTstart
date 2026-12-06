#!/usr/bin/env python3
"""Add s6 representative and residual screening indices to a validated EX DB.

All joins use the previously validated numeric keys, never FASTA names.
Run bucket jobs independently, then finalize once all bucket reports are done.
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
import shutil
import subprocess
import sys
import time
import uuid
from ex_family_global import load
from mmseqs_records import MMseqsData


def save(path, value):
    tmp=path.with_name(path.name+'.tmp')
    tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)


def run(cmd, log):
    log.write(json.dumps(cmd)+'\n');log.flush()
    subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)


def bucket(a):
    start=time.monotonic();db=a.db;w=a.work
    manifest=json.loads((db/'ex_family_manifest.json').read_text())
    if manifest['status']!='ready':raise ValueError('Base EX DB is not ready')
    rows=json.loads((w/'production_family_map/report.json').read_text())['buckets']
    i=a.index-1;meta=rows[i];b=meta['bucket'];out=db/'ex_search_v1'/b
    out.mkdir(parents=True,exist_ok=True)
    if (out/'done').exists():
        report=json.loads((out/'report.json').read_text())
        if report['database_id']!=manifest['database_id']:raise ValueError('Wrong base DB')
        print(json.dumps(report));return
    fam=load(w/'production_family_map'/b/'raw_family.u32')
    reps=load(w/'numeric80'/b/'representative_source_keys.u32')
    is_rep=bytearray(len(fam))
    for key in reps:is_rep[key]=1
    src=Path(json.loads((w/'numeric80'/b/'report.json').read_text())['source_prefix'])
    residue_keys=array.array('I',(k for k,f in enumerate(fam) if f==0))
    if len(residue_keys)!=meta['residual_raw']:raise ValueError('Residual partition mismatch')
    if sys.byteorder!='little':residue_keys.byteswap()
    with (out/'residual_source_keys.u32').open('wb') as f:residue_keys.tofile(f)
    count=0;families=set();digest=hashlib.sha256()
    with MMseqsData(src) as data,MMseqsData(Path(str(src)+'_h')) as heads,\
            Path(str(src)+'.index').open() as si,Path(str(src)+'_h.index').open() as hi,\
            (out/'recovered80.faa').open('wb') as dest:
        for line in si:
            key,off,size=map(int,line.split());hk,ho,hs=map(int,next(hi).split())
            if key!=hk:raise ValueError('Source/header key mismatch')
            if not is_rep[key] or not fam[key]:continue
            header=heads[ho:ho+hs].rstrip(b'\n\x00').decode()
            taxid=header.split('@@')[-1].split()[0]
            if not taxid.isdigit():raise ValueError('Missing taxid')
            nid='n_%s%03d%012d@@%s'%(manifest['nid_namespace'],i,key,taxid)
            sequence=data[off:off+size].rstrip(b'\n\x00')
            record=('>EXF%09d__%s\n'%(fam[key],nid)).encode()+sequence+b'\n'
            dest.write(record);digest.update(record);count+=1;families.add(int(fam[key]))
    (out/'family_ids.txt').write_text(''.join(str(f)+'\n' for f in sorted(families)))
    with (out/'index.log').open('w') as log:
        if meta['residual_raw']:
            run([a.mmseqs,'createdb',str(db/'exclude/subdb'/('sub_'+b+'.faa')),
                 str(out/'residual'),'--shuffle','0','-v','1'],log)
            # createdb --shuffle 0 must preserve our dense residual key order.
            with (out/'residual.index').open() as f:
                n=0
                for n,line in enumerate(f,1):
                    if int(line.split()[0])!=n-1:raise ValueError('Residual keys reordered')
            if n!=meta['residual_raw']:raise ValueError('Residual index record mismatch')
    report=dict(schema=1,database_id=manifest['database_id'],bucket=b,index=a.index,
                recovered80_records=count,residual_records=meta['residual_raw'],
                recovered_raw=meta['recovered_raw'],raw_records=meta['raw_records'],
                representative_sha256=digest.hexdigest(),wall_s=time.monotonic()-start)
    save(out/'report.json',report);(out/'done').touch();print(json.dumps(report),flush=True)


def finalize(a):
    db=a.db;out=db/'ex_search_v1';mp=db/'ex_search_manifest.json'
    if mp.exists() and json.loads(mp.read_text()).get('status')=='ready':
        print(mp.read_text());return
    start=time.monotonic();base=json.loads((db/'ex_family_manifest.json').read_text())
    reports=[];families=set()
    for line in (db/'search/subdb/subdb_list.txt').read_text().splitlines():
        b=line.split('\t')[0];part=out/b
        if not (part/'done').exists():raise ValueError('Incomplete bucket: '+b)
        report=json.loads((part/'report.json').read_text())
        if report['database_id']!=base['database_id']:raise ValueError('Wrong database ID')
        original=json.loads((db/'build_reports'/('%03d.json'%report['index'])).read_text())
        report['residues']=original['residues'];reports.append(report)
        families.update(map(int,(part/'family_ids.txt').read_text().split()))
    if len(families)!=base['qualified_families']:raise ValueError('A recovered family lacks a representative')
    with (out/'recovered80.faa').open('wb') as target:
        for report in reports:
            with (out/report['bucket']/'recovered80.faa').open('rb') as source:
                shutil.copyfileobj(source,target,16*1024*1024)
    with (out/'index.log').open('w') as log:
        run([a.mmseqs,'createdb',str(out/'recovered80.faa'),str(out/'recovered80'),
             '--shuffle','0','-v','1'],log)
        run([a.mmseqs,'createindex',str(out/'recovered80'),str(out/'tmp_index'),
             '-s','6','--threads',str(a.threads),'-v','2'],log)
    count=sum(1 for _ in (out/'recovered80.index').open())
    if count!=sum(r['recovered80_records'] for r in reports):raise ValueError('Representative index count mismatch')
    save(mp,dict(schema=1,status='ready',database_id=base['database_id'],route_id=str(uuid.uuid4()),
                 route='recovered80 s6 -> full family expansion; residual ungapped candidates -> selected-sst',
                 recovered_db='ex_search_v1/recovered80',recovered80_records=count,
                 family_count=len(families),buckets=reports,finalize_wall_s=time.monotonic()-start))
    (out/'done').touch();print(mp.read_text(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('bucket','finalize'));p.add_argument('--db',type=Path,required=True)
    p.add_argument('--work',type=Path,required=True);p.add_argument('--mmseqs',default='mmseqs')
    p.add_argument('--threads',type=int,default=6);p.add_argument('--index',type=int,default=int(os.environ.get('LSB_JOBINDEX','0')))
    a=p.parse_args()
    for tool_name in ("mmseqs", "diamond", "hmmpress", "hmmbuild"):
        if hasattr(a,tool_name):setattr(a,tool_name,bundled_tool(getattr(a,tool_name)))
    {'bucket':bucket,'finalize':finalize}[a.action](a)
