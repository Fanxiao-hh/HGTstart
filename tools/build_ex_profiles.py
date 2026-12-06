#!/usr/bin/env python3
"""Build real HMMER and MMseqs profiles from all original qualified EX genes.

The existing numeric family map defines membership. No old FASTA names are used
as join keys. Shards own disjoint complete families and can run on any scheduler.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lib"))
from vendor_tools import find_tool as bundled_tool
import argparse
import array
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import struct
import subprocess
import sys
import time
import uuid
from mmseqs_records import MMseqsData, fasta_records


def save(path, value):
    tmp=path.with_name(path.name+'.tmp')
    tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)


def u32(path):
    a=array.array('I');a.frombytes(path.read_bytes())
    if sys.byteorder!='little':a.byteswap()
    return a


def run(cmd, out, label, events):
    start=time.monotonic();before=resource.getrusage(resource.RUSAGE_CHILDREN)
    cmd=list(map(str,cmd))
    with (out/(label+'.log')).open('w') as log:
        result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    events.append(dict(stage=label,command=cmd,returncode=result.returncode,
                       wall_s=time.monotonic()-start,cpu_s=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime))
    save(out/'commands.json',events)
    if result.returncode:raise RuntimeError('Failed '+label+'; see '+str(out/(label+'.log')))


def dbtype(prefix):
    return struct.unpack('<I',Path(str(prefix)+'.dbtype').read_bytes())[0]&0xffff


def build_indices(a, dest, events):
    """Overlap the single-CPU HMM index with MMseqs under the same CPU budget."""
    jobs=[('hmmpress',[a.hmmpress,'-f',dest/'families.hmm']),
          ('profile_index',[a.mmseqs,'createindex',dest/'profiles',dest/'tmp_index',
                            '-s',6,'-k',5,'--threads',max(1,a.threads-1),'-v',2])]
    def execute(label, command):
        cmd=list(map(str,command));start=time.monotonic()
        with (dest/(label+'.log')).open('w') as log:
            result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
        return dict(stage=label,command=cmd,returncode=result.returncode,wall_s=time.monotonic()-start,
                    timing_note='Parallel index stages overlap; their wall times must not be added.')
    start=time.monotonic();before=resource.getrusage(resource.RUSAGE_CHILDREN)
    with ThreadPoolExecutor(max_workers=min(2,max(1,a.threads))) as pool:
        futures=[pool.submit(execute,label,cmd) for label,cmd in jobs]
        for future in as_completed(futures):
            events.append(future.result());save(dest/'commands.json',events)
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    if any(e['returncode'] for e in events):raise RuntimeError('Profile indexing failed; inspect commands and logs')
    return dict(parallel=a.threads>1,wall_s=time.monotonic()-start,
                cpu_s=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
                allocated_threads=a.threads)


def prepare(a):
    start=time.monotonic();a.out.mkdir(parents=True,exist_ok=True)
    if (a.out/'prepare.done').exists():print((a.out/'prepare_report.json').read_text());return
    if (a.out/'prepare.started').exists():raise RuntimeError('Incomplete preparation; inspect before restarting')
    (a.out/'prepare.started').touch()
    base=json.loads((a.db/'ex_family_manifest.json').read_text())
    family_map=getattr(a,'family_map',None) or a.work/'production_family_map'
    representative_map=getattr(a,'representative_map',None) or a.work/'numeric80'
    mapping=json.loads((family_map/'report.json').read_text())
    if base['status']!='ready' or mapping['minimum_original_genes']!=5:raise ValueError('Expected validated five-original-gene family map')
    counts=u32(family_map/'family_raw_counts.u32')
    family_by_key=[array.array('I') for _ in range(a.shards)]
    centers={};outputs=[];parts=[];nrecords=0
    for i in range(a.shards):
        part=a.out/('part_%03d'%(i+1));part.mkdir();parts.append(part)
        outputs.append((part/'sequences.faa').open('wb'))
    try:
        for bi,meta in enumerate(mapping['buckets']):
            bucket=meta['bucket'];families=u32(family_map/bucket/'raw_family.u32')
            reps=u32(representative_map/bucket/'representative_source_keys.u32')
            source=a.db/'recovered/subdb'/('sub_'+bucket+'.faa')
            expected=(k for k,f in enumerate(families) if f)
            prefix='n_%s%03d'%(base['nid_namespace'],bi);n=0
            for header,seq in fasta_records(source):
                nid=header.decode().split()[0];raw_key=next(expected,None)
                number=nid.split('@@')[0]
                if raw_key is None or not number.startswith(prefix) or len(number)!=len(prefix)+12 or int(number[len(prefix):])!=raw_key:
                    raise ValueError('Unique numeric source order mismatch in '+bucket)
                family=int(families[raw_key]);shard=(family-1)%a.shards;local_key=len(family_by_key[shard])
                family_by_key[shard].append(family)
                outputs[shard].write(b'>'+nid.encode()+b'\n'+seq+b'\n')
                j=family-1-meta['global_start']
                if 0<=j<len(reps) and reps[j]==raw_key:
                    if family in centers:raise ValueError('Duplicate family center')
                    centers[family]=local_key
                n+=1;nrecords+=1
            if next(expected,None) is not None or n!=meta['recovered_raw']:raise ValueError('Recovered record count mismatch')
            print('PARTITIONED',bucket,n,flush=True)
    finally:
        for f in outputs:f.close()
    reports=[]
    for i,part in enumerate(parts):
        grouped=defaultdict(list)
        for key,family in enumerate(family_by_key[i]):grouped[family].append(key)
        metadata={}
        with (part/'cluster').open('wb') as data,(part/'cluster.index').open('w') as index:
            for family,keys in sorted(grouped.items()):
                if len(keys)!=counts[family-1] or len(keys)<5:raise ValueError('Wrong original family size')
                center=centers[family]
                if center not in keys:raise ValueError('Family center missing')
                ordered=[center]+[key for key in keys if key!=center]
                record=(''.join(str(key)+'\n' for key in ordered)).encode()+b'\0'
                offset=data.tell();data.write(record);index.write('%d\t%d\t%d\n'%(center,offset,len(record)))
                metadata[str(center)]=dict(family=family,original_genes=len(keys))
        (part/'cluster.dbtype').write_bytes(struct.pack('<I',6))
        save(part/'families.json',metadata)
        report=dict(part=i+1,families=len(metadata),original_genes=len(family_by_key[i]))
        reports.append(report)
    if nrecords!=base['counts']['recovered'] or len(centers)!=base['qualified_families']:raise ValueError('Global conservation check failed')
    report=dict(schema=1,database_id=base['database_id'],minimum_original_genes=5,
                families=len(centers),original_genes=nrecords,shards=a.shards,parts=reports,
                alignment_method='MMseqs result2msa center-star, all original family members, filter-msa0',
                source='unique numeric mapped recovered/subdb; existing30identity/80coverage families',
                family_map=str(family_map),representative_map=str(representative_map),
                dedup_identity=base.get('dedup_identity',0.8),dedup_coverage=base.get('dedup_coverage',0.8),
                wall_s=time.monotonic()-start)
    save(a.out/'prepare_report.json',report);(a.out/'prepare.done').touch();print(json.dumps(report),flush=True)


def alignment_repair(target, cluster, out, events, mafft='mafft'):
    """Realign exceptional families where result2msa emitted DUMMY rows."""
    target=Path(target);cluster=Path(cluster)
    cluster_index={int(k):(int(o),int(s)) for k,o,s in (l.split() for l in Path(str(cluster)+'.index').read_text().splitlines())}
    def records(prefix, keys):
        found={}
        with MMseqsData(prefix) as data,Path(str(prefix)+'.index').open() as index:
            for line in index:
                key,off,size=map(int,line.split())
                if key in keys:found[key]=data[off:off+size].rstrip(b'\x00\n')
                if len(found)==len(keys):break
        if set(found)!=keys:raise ValueError('Missing numeric record for MSA repair')
        return found
    def repair(key, meta):
        off,size=cluster_index[key]
        with MMseqsData(cluster) as data:keys={int(row.split()[0]) for row in data[off:off+size].rstrip(b'\x00\n').splitlines()}
        if len(keys)!=meta['original_genes']:raise ValueError('Repair cluster count mismatch')
        seqs=records(target,keys);heads=records(Path(str(target)+'_h'),keys)
        expected={heads[k].split()[0]:seqs[k].upper() for k in keys}
        if len(expected)!=len(keys):raise ValueError('Duplicate source ID before MSA repair')
        folder=out/'msa_repairs'/('EXF%09d'%meta['family']);folder.mkdir(parents=True,exist_ok=True)
        with (folder/'input.faa').open('wb') as f:
            for k in sorted(keys):f.write(b'>'+heads[k].split()[0]+b'\n'+seqs[k]+b'\n')
        # Low-complexity proteins rich in G/A/C/T/N can fool alphabet detection.
        cmd=[mafft,'--amino','--anysymbol','--auto','--thread','1',str(folder/'input.faa')];start=time.monotonic()
        with (folder/'aligned.faa').open('wb') as f,(folder/'mafft.log').open('wb') as log:
            r=subprocess.run(cmd,stdout=f,stderr=log)
        events.append(dict(stage='msa_repair',family=meta['family'],command=cmd,returncode=r.returncode,wall_s=time.monotonic()-start))
        save(out/'commands.json',events)
        if r.returncode:raise RuntimeError('MAFFT family repair failed: '+str(folder))
        rows=[(h.split()[0],s.upper()) for h,s in fasta_records(folder/'aligned.faa')]
        if len(rows)!=len(expected) or {h:s.replace(b'-',b'').replace(b'.',b'') for h,s in rows}!=expected:
            raise ValueError('MAFFT repair changed or dropped original sequences')
        return rows
    return repair


def normalize_msa(prefix, metadata, output, repair=None):
    digest=hashlib.sha256();models=0;sequences=0;seen=set();repaired=[]
    with MMseqsData(prefix) as data,Path(str(prefix)+'.index').open() as index,output.open('wb') as out:
        for line in index:
            key,off,size=map(int,line.split());meta=metadata[str(key)];family=meta['family']
            if family in seen:raise ValueError('Duplicate MSA family')
            seen.add(family);rows=[];head=None;seq=[]
            for row in data[off:off+size].rstrip(b'\x00').splitlines():
                if row.startswith(b'>'):
                    if head is not None:rows.append((head,b''.join(seq)))
                    head=row[1:].split()[0];seq=[]
                elif row.strip():seq.append(row.strip())
            if head is not None:rows.append((head,b''.join(seq)))
            invalid=len(rows)!=meta['original_genes'] or len(set(h for h,s in rows))!=len(rows) or any(h==b'DUMMY' for h,s in rows)
            if invalid and repair is not None:rows=repair(key,meta);repaired.append(family)
            if len(rows)!=meta['original_genes'] or len(set(h for h,s in rows))!=len(rows) or any(h==b'DUMMY' for h,s in rows):raise ValueError('MSA member count/uniqueness mismatch')
            if len({len(s) for h,s in rows})!=1 or not rows[0][1]:raise ValueError('Invalid aligned lengths')
            name=('EXF%09d'%family).encode()
            record=b'# STOCKHOLM 1.0\n#=GF ID '+name+b'\n#=GF AC '+name+b'\n'
            record+=b''.join(h+b' '+s.upper()+b'\n' for h,s in rows)+b'//\n'
            out.write(record);digest.update(record);models+=1;sequences+=len(rows)
    if models!=len(metadata):raise ValueError('Missing family alignment')
    return dict(models=models,original_genes=sequences,msa_sha256=digest.hexdigest(),mafft_repaired_families=repaired)


def profile_names(prefix):
    names=[]
    with MMseqsData(Path(str(prefix)+'_h')) as data,Path(str(prefix)+'_h.index').open() as index:
        for line in index:
            key,off,size=map(int,line.split());names.append(data[off:off+size].rstrip(b'\x00\n').split()[0].decode())
    return names


def worker(a):
    if not (a.out/'prepare.done').exists():raise ValueError('Preparation incomplete')
    prep=json.loads((a.out/'prepare_report.json').read_text())
    if not 1<=a.index<=prep['shards']:raise ValueError('Invalid part')
    part=a.out/('part_%03d'%a.index)
    if (part/'done').exists():print((part/'report.json').read_text());return
    start=time.monotonic();events=json.loads((part/'commands.json').read_text()) if (part/'commands.json').exists() else [];metadata=json.loads((part/'families.json').read_text())
    mm=a.mmseqs;target=part/'sequences';msa=part/'alignment';sto=part/'families.sto'
    if not any(e['stage']=='sequence_index' and e['returncode']==0 for e in events):
        run([mm,'createdb',part/'sequences.faa',target,'--shuffle',0,'--dbtype',1,'--threads',a.threads,'-v',1],part,'sequence_index',events)
    # The dense keys chosen during preparation must survive createdb unchanged.
    n=0
    with Path(str(target)+'.index').open() as f:
        for n,line in enumerate(f,1):
            if int(line.split()[0])!=n-1:raise ValueError('Source keys reordered')
    if n!=sum(m['original_genes'] for m in metadata.values()):raise ValueError('Source record count mismatch')
    if not any(e['stage']=='family_msa' and e['returncode']==0 for e in events):
        run([mm,'result2msa',target,target,part/'cluster',msa,'--msa-format-mode',2,'--filter-msa',0,
             '--threads',a.threads,'-v',2],part,'family_msa',events)
    report=normalize_msa(msa,metadata,sto,alignment_repair(target,part/'cluster',part,events))
    run([a.hmmbuild,'--cpu',max(1,a.threads-1),'--amino','--informat','stockholm','-o',part/'hmmbuild_summary.txt',
         part/'families.hmm',sto],part,'hmmbuild',events)
    names=[]
    with (part/'families.hmm').open() as f:
        for line in f:
            if line.startswith('NAME '):names.append(line.split()[1])
            if line.startswith('NSEQ ') and int(line.split()[1])<5:raise ValueError('HMM has fewer than5 original genes')
    expected={'EXF%09d'%m['family'] for m in metadata.values()}
    if len(names)!=len(expected) or set(names)!=expected:raise ValueError('HMM family mapping mismatch')
    run([mm,'convertmsa',sto,part/'msa','--identifier-field',0,'-v',1],part,'convertmsa',events)
    run([mm,'msa2profile',part/'msa',part/'profiles','--match-mode',1,'--match-ratio',0.5,
         '--filter-msa',0,'--msa-type',2,'--threads',a.threads,'-v',1],part,'msa2profile',events)
    if dbtype(part/'profiles')!=2:raise ValueError('Not a genuine MMseqs profile database')
    names=profile_names(part/'profiles')
    if len(names)!=len(expected) or set(names)!=expected:raise ValueError('MMseqs profile family mapping mismatch')
    report.update(part=a.index,mmseqs_dbtype=2,wall_s=time.monotonic()-start,commands=events)
    save(part/'report.json',report);(part/'done').touch();print(json.dumps(report),flush=True)


def merge_profiles(parts, output):
    """Concatenate binary profile records verbatim, rekeying only their indices."""
    count=0
    with output.open('wb') as dest,Path(str(output)+'.index').open('w') as index,\
         Path(str(output)+'_h').open('wb') as heads,Path(str(output)+'_h.index').open('w') as hi,\
         Path(str(output)+'.lookup').open('w') as lookup:
        for part in parts:
            prefix=part/'profiles'
            hindex={int(k):(int(o),int(s)) for k,o,s in (l.split() for l in Path(str(prefix)+'_h.index').read_text().splitlines())}
            with MMseqsData(prefix) as data,MMseqsData(Path(str(prefix)+'_h')) as hd,Path(str(prefix)+'.index').open() as source:
                for line in source:
                    key,off,size=map(int,line.split());raw=data[off:off+size];ho,hs=hindex[key];header=hd[ho:ho+hs]
                    name=header.rstrip(b'\x00\n').split()[0].decode()
                    index.write('%d\t%d\t%d\n'%(count,dest.tell(),len(raw)));dest.write(raw)
                    hi.write('%d\t%d\t%d\n'%(count,heads.tell(),len(header)));heads.write(header)
                    lookup.write('%d\t%s\t0\n'%(count,name));count+=1
    Path(str(output)+'.dbtype').write_bytes(Path(str(parts[0]/'profiles')+'.dbtype').read_bytes())
    Path(str(output)+'_h.dbtype').write_bytes(Path(str(parts[0]/'profiles')+'_h.dbtype').read_bytes())
    Path(str(output)+'.source').write_text('0\tEX_family_MSAs\n')
    return count


def finalize(a):
    start=time.monotonic();prep=json.loads((a.out/'prepare_report.json').read_text())
    parts=[a.out/('part_%03d'%i) for i in range(1,prep['shards']+1)]
    reports=[]
    for p in parts:
        if not (p/'done').exists():raise ValueError('Incomplete part '+str(p))
        reports.append(json.loads((p/'report.json').read_text()))
    if sum(r['models'] for r in reports)!=prep['families'] or sum(r['original_genes'] for r in reports)!=prep['original_genes']:
        raise ValueError('Global model/member conservation failed')
    dest=a.db/'ex_profiles_v1';dest.mkdir(exist_ok=True);manifest=a.db/'ex_profile_manifest.json'
    if manifest.exists():raise ValueError('Profile manifest exists; inspect before replacing')
    events=[]
    with (dest/'families.hmm').open('wb') as out:
        for p in parts:
            with (p/'families.hmm').open('rb') as f:shutil.copyfileobj(f,out,16*1024*1024)
    if merge_profiles(parts,dest/'profiles')!=prep['families']:raise ValueError('Merged profile count mismatch')
    index_timing=build_indices(a,dest,events)
    names=profile_names(dest/'profiles')
    if len(names)!=prep['families'] or len(set(names))!=prep['families'] or dbtype(dest/'profiles')!=2:raise ValueError('Invalid merged profile DB')
    for suffix in ['h3f','h3i','h3m','h3p']:
        if not (dest/('families.hmm.'+suffix)).is_file():raise ValueError('Missing pressed HMM index')
    report=dict(schema=1,status='ready',database_id=prep['database_id'],profile_route_id=str(uuid.uuid4()),
                classifier='mmseqs_profile_s6',mmseqs_profile_db='ex_profiles_v1/profiles',
                hmm='ex_profiles_v1/families.hmm',mmseqs_dbtype=2,kmer=5,sensitivity=6,
                family_count=prep['families'],original_genes=prep['original_genes'],minimum_original_genes=5,
                msa_method=prep['alignment_method'],profile_match_mode=1,profile_match_ratio=0.5,
                parts=[dict(part=r['part'],models=r['models'],msa_sha256=r['msa_sha256'],
                            mafft_repaired_families=r.get('mafft_repaired_families',[])) for r in reports],
                wall_s=time.monotonic()-start,index_timing=index_timing,commands=events)
    save(manifest,report);save(a.out/'finalize_report.json',report);(a.out/'done').touch();print(json.dumps(report),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['prepare','worker','finalize'])
    p.add_argument('--db',type=Path,required=True);p.add_argument('--work',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--shards',type=int,default=96);p.add_argument('--threads',type=int,default=8)
    p.add_argument('--family-map',type=Path,help='Validated global family mapping directory')
    p.add_argument('--representative-map',type=Path,help='Per-bucket dedup representative mapping directory')
    p.add_argument('--index',type=int,default=int(os.environ.get('LSB_JOBINDEX','0')))
    p.add_argument('--mmseqs',default='mmseqs');p.add_argument('--hmmbuild',default='hmmbuild');p.add_argument('--hmmpress',default='hmmpress')
    a=p.parse_args()
    for tool_name in ("mmseqs", "diamond", "hmmpress", "hmmbuild"):
        if hasattr(a,tool_name):setattr(a,tool_name,bundled_tool(getattr(a,tool_name)))
    {'prepare':prepare,'worker':worker,'finalize':finalize}[a.action](a)
