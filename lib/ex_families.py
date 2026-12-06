"""Portable EX family metadata, immutable search caches, and indexed extraction."""
import hashlib
from contextlib import closing
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import time
import ex_search
from mmseqs_records import fasta_records


def manifest(db):
    path=Path(db)/'ex_family_manifest.json'
    if not path.exists():return None
    value=json.loads(path.read_text())
    if value.get('schema')!=1 or value.get('status')!='ready':
        raise RuntimeError('EX family database is incomplete or unsupported: '+str(path))
    return value


def search_dir(db):
    m=manifest(db)
    return str(Path(db)/m['search_view']) if m else str(Path(db)/'exclude/subdb')


def _signature(args):
    m=manifest(args.db)
    if not m:return None
    routing=ex_search.load_manifest(args.db)
    query=Path(args.workdir)/'filesdir/all.faa'
    engine=getattr(args,'sst','diamond')
    if engine=='auto':engine='diamond'
    return dict(version=3,database_id=m['database_id'],route_id=routing['route_id'],profile_route_id=routing['profile_route_id'],
                query_sha256=hashlib.sha256(query.read_bytes()).hexdigest(),
                engine=engine,parameters=ex_search.PARAMETERS)


def cache_path(args):return Path(args.workdir)/'ex_family_search'


def _outputs_exist(root, queries, db):
    buckets=[line.split('\t')[0] for line in (Path(search_dir(db))/'subdb_list.txt').read_text().splitlines() if line.strip()]
    return all((root/q/(b+'.tsv')).is_file() for q in queries for b in buckets)


def valid_cache(args):
    sig=_signature(args)
    if sig is None:return False
    root=cache_path(args);done=root/'complete.json';plan=root/'shard_plan.json'
    if done.exists():
        if json.loads(done.read_text()).get('signature')!=sig:return False
    elif plan.exists():
        p=json.loads(plan.read_text())
        if p['signature']!=sig:return False
        for part in p['shards']:
            marker=root/'shards'/('case%d'%part['case_id'])/'complete.json'
            if not marker.exists():return False
            data=json.loads(marker.read_text())
            if data.get('signature')!=sig or data.get('queries')!=part['queries']:return False
    else:return False
    queries=[h.decode().split()[0] for h,s in fasta_records(Path(args.workdir)/'filesdir/all.faa')]
    return _outputs_exist(root,queries,args.db)


def lookup(db,bucket,nids):
    path=Path(db)/'mapping'/(bucket+'.sqlite')
    # mode=ro prevents accidental creation or writes to published databases.
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as con:
        nids=list(nids);result={}
        for first in range(0,len(nids),400):
            chunk=nids[first:first+400]
            sql='SELECT nid,family,taxid,original_header,sha256,offset,length FROM records WHERE nid IN ('+','.join('?' for _ in chunk)+')'
            result.update((row[0],row[1:]) for row in con.execute(sql,chunk))
    return result


def _command(args, buildtree, query, out):
    engine=getattr(args,'sst','diamond')
    if engine=='auto':engine='diamond'
    return [str(Path(buildtree).with_name('exsearch')),'--query',str(query),'--db',str(args.db),
            '--out',str(out),'--engine',engine,'--threads',str(max(1,args.th*(getattr(args,'pj',1) or 1)))]


def annotate(args,run,buildtree,rows):
    """Global s6 profile family assignment; formal search here or in query cases."""
    sig=_signature(args)
    if sig is None:return rows
    start=time.monotonic();root=cache_path(args);query=Path(args.workdir)/'filesdir/all.faa'
    case_n=getattr(args,'case',0) or 0;gate_file=root/'gate/gate_families.json'
    gate_signature=root/'gate_signature.json'
    gate_ok=gate_file.exists() and gate_signature.exists() and json.loads(gate_signature.read_text())==sig
    if not valid_cache(args):
        if not gate_ok:
            if root.exists():shutil.rmtree(root)
            root.mkdir(parents=True)
            command=_command(args,buildtree,query,root)
            if case_n:command+=['--gate-only']
            run(command)
            if not gate_file.is_file():raise RuntimeError('s6 gate did not finish')
            ex_search.atomic_json(gate_signature,sig)
            if not case_n:
                if not _outputs_exist(root,[r[0] for r in rows],args.db):raise RuntimeError('Incomplete EX cascade outputs')
                ex_search.atomic_json(root/'complete.json',dict(signature=sig,search_wall_s=time.monotonic()-start))
        elif not case_n:
            # A prior sharded preparation is reusable, but no partial formal cache is.
            staging=root/'unsharded_retry'
            if staging.exists():shutil.rmtree(staging)
            run(_command(args,buildtree,query,staging)+['--gate-json',str(gate_file)])
            for row in rows:
                target=root/row[0]
                if target.exists():shutil.rmtree(target)
                (staging/row[0]).replace(target)
            if not _outputs_exist(root,[r[0] for r in rows],args.db):raise RuntimeError('Incomplete EX cascade retry')
            ex_search.atomic_json(root/'complete.json',dict(signature=sig,search_wall_s=time.monotonic()-start))
        if case_n:
            plan_path=root/'shard_plan.json'
            if plan_path.exists():
                plan=json.loads(plan_path.read_text())
                if plan['signature']!=sig or plan['case_n']!=case_n:
                    raise RuntimeError('Existing EX query partition differs; use a new workdir or finish the original cases')
            else:
                records=list(fasta_records(query));parts=[];base,extra=divmod(len(records),case_n);first=0
                for i in range(1,case_n+1):
                    size=base+(i<=extra);selected=records[first:first+size];first+=size
                    folder=root/'shards'/('case%d'%i);folder.mkdir(parents=True,exist_ok=True)
                    with (folder/'query.faa').open('wb') as f:
                        for h,s in selected:f.write(b'>'+h+b'\n'+s+b'\n')
                    parts.append(dict(case_id=i,queries=[h.decode().split()[0] for h,s in selected]))
                ex_search.atomic_json(plan_path,dict(signature=sig,case_n=case_n,shards=parts))
            print('[step0] EX formal searches partitioned into %d query cases; each query occurs once'%case_n)
    gated=json.loads(gate_file.read_text());details=[];assigned=0
    for row in rows:
        q=row[0];d=gated['queries'][q]
        while len(row)<11:row.append('NA')
        row[10]=d['family'];assigned+=row[10]!='NA';details.append(dict(query=q,**d))
    (Path(args.workdir)/'ex_family_annotations.json').write_text(json.dumps(details,indent=2)+'\n')
    print('[step0] EX families: %d/%d assigned by MMseqs -s 6 against family profiles; formal engine=%s'%(assigned,len(rows),sig['engine']))
    return rows


def run_case(args, run, buildtree):
    """Run one disjoint query shard before the existing family-clustering shard."""
    case_id=getattr(args,'case_id',0) or 0
    if not case_id or not manifest(args.db):return
    root=cache_path(args);sig=_signature(args)
    if valid_cache(args):return
    plan_path=root/'shard_plan.json'
    if not plan_path.exists():raise RuntimeError('EX query shards not prepared; run step0 --case N without --case-id first')
    plan=json.loads(plan_path.read_text())
    if plan['signature']!=sig or plan['case_n']!=args.case or not 1<=case_id<=plan['case_n']:
        raise RuntimeError('EX shard signature or case count mismatch')
    part=plan['shards'][case_id-1];folder=root/'shards'/('case%d'%case_id);marker=folder/'complete.json'
    if marker.exists() and json.loads(marker.read_text()).get('signature')==sig and _outputs_exist(root,part['queries'],args.db):return
    out=folder/'output'
    if out.exists():shutil.rmtree(out)
    start=time.monotonic()
    if part['queries']:
        run(_command(args,buildtree,folder/'query.faa',out)+['--gate-json',str(root/'gate/gate_families.json')])
        if not _outputs_exist(out,part['queries'],args.db):raise RuntimeError('Incomplete EX query case '+str(case_id))
        for q in part['queries']:
            target=root/q
            if target.exists():shutil.rmtree(target)
            (out/q).replace(target)
    ex_search.atomic_json(marker,dict(signature=sig,queries=part['queries'],wall_s=time.monotonic()-start))
    print('[step0] EX case %d/%d completed %d queries'%(case_id,args.case,len(part['queries'])))


def cached_args(args,rep_fa):
    if not manifest(args.db):return []
    if not getattr(args,'_ex_family_cache_validated',False) and not valid_cache(args):
        raise RuntimeError('EX family cache missing, incomplete, or parameters changed; rerun step0')
    with open(rep_fa) as f:token=f.readline().lstrip('>').split()[0]
    return ['--batch-exdb-dir',str(cache_path(args)),'--ex-batch-query',token,
            '--ex-family-db',os.path.abspath(args.db)]


def extract_indexed(subdb,bucket,nids):
    """Return None for legacy buckets; seek exact records for new databases."""
    db=Path(subdb).resolve().parent.parent
    if not (db/'ex_family_manifest.json').is_file():return None
    records=lookup(db,bucket,nids);got={};defn={}
    with (db/'search/subdb'/('sub_'+bucket+'.faa')).open('rb') as f:
        for nid,record in records.items():
            family,taxid,original,sha,offset,length=record
            f.seek(offset);raw=f.read(length);header,seq=raw.split(b'\n',1);seq=b''.join(seq.split())
            if header!=b'>'+nid.encode() or hashlib.sha256(seq).hexdigest()!=sha:
                raise ValueError('EX FASTA index/sequence mismatch: '+nid)
            got[nid]=seq.decode()
            # Keep taxonomic labels but replace ambiguous source NIDs with the unique ID.
            if '--' in original and re.search(r'n_\d+@@\d+',original):
                defn[nid]=re.sub(r'n_\d+@@\d+',nid,original).split()[0]
    return got,defn
