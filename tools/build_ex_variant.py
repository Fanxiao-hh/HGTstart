#!/usr/bin/env python3
"""Build taxonomy-conserving EX family variants over an immutable search view.

Only family assignments change. Full original sequences, NIDs, taxids, SHA256,
offsets and formal search indices are shared with the validated base database.
All unrecovered original records stay in their original phylum subdatabase.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lib"))
from vendor_tools import find_tool as bundled_tool
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import shutil
import sqlite3
import tempfile
import time
import uuid
from build_ex_profiles import save, u32, run
from mmseqs_records import fasta_records


def initialize(a):
    if a.output.resolve()==a.base.resolve():raise ValueError('Variant cannot replace its base')
    base=json.loads((a.base/'ex_family_manifest.json').read_text())
    family=json.loads((a.family_map/'report.json').read_text())
    if base['status']!='ready' or not (a.family_map/'done').exists():raise ValueError('Unfinished base or family mapping')
    if family['raw_records']!=base['counts']['search'] or family['minimum_original_genes']!=5:raise ValueError('Incompatible family mapping')
    a.output.mkdir(parents=True,exist_ok=True);manifest=a.output/'ex_family_manifest.json'
    if manifest.exists():
        m=json.loads(manifest.read_text())
        if m['base_database_id']!=base['database_id'] or m['family_map']!=str(a.family_map.resolve()):raise ValueError('Existing variant has different sources')
        return
    for name in ['subdb','idx','routinedatabase','search']:
        (a.output/name).symlink_to((a.base/name).resolve(),target_is_directory=True)
    for name in ['mapping','recovered/subdb','exclude/subdb','build_reports','ex_search_v1']:(a.output/name).mkdir(parents=True)
    m=dict(base);m.update(status='building',database_id=str(uuid.uuid4()),base_database_id=base['database_id'],
        base_database=str(a.base.resolve()),family_map=str(a.family_map.resolve()),
        dedup_identity=family['identity'],dedup_coverage=family['coverage'],
        qualified_families=family['qualified_families'],counts=dict(search=family['raw_records'],
            recovered=family['recovered_original_genes'],exclude=family['residual_original_genes']),
        route='Real family profile s6 -> original members; residual candidates -> selected-sst',
        source_conserved=False,note='Within-subdb dedup mapping retained; all original genes/taxids conserved in recovered+residual views.')
    m.pop('ready_time',None);save(manifest,m)


def update_families(con, families):
    n,lo,hi=con.execute('SELECT COUNT(*),MIN(source_key),MAX(source_key) FROM records').fetchone()
    if n!=len(families) or (n and (lo!=0 or hi!=n-1)):raise ValueError('Source keys are not a complete dense original population')
    con.execute('DROP INDEX IF EXISTS family_idx')
    con.create_function('new_family',1,lambda key:int(families[key]),deterministic=True)
    con.execute('UPDATE records SET family=new_family(source_key)')
    con.execute('CREATE INDEX family_idx ON records(family)');con.commit()
    if con.execute('SELECT COUNT(*) FROM records WHERE family>0').fetchone()[0]!=sum(bool(f) for f in families):raise ValueError('Family update count mismatch')


def partition_fasta(source, recovered, residual, families, namespace, bucket_index):
    totals=Counter();rescued=Counter();left=Counter();n=0
    with recovered.open('wb') as yes,residual.open('wb') as no:
        for key,(header,seq) in enumerate(fasta_records(source)):
            if key>=len(families):raise ValueError('Unexpected extra source record')
            nid=header.decode().split()[0];stem,sep,taxid=nid.rpartition('@@')
            if not sep or not taxid.isdigit() or stem!='n_%s%03d%012d'%(namespace,bucket_index,key):raise ValueError('Original NID order/taxonomy mismatch')
            record=b'>'+header+b'\n'+seq+b'\n';totals[taxid]+=1;n+=1
            if families[key]:yes.write(record);rescued[taxid]+=1
            else:no.write(record);left[taxid]+=1
    if n!=len(families) or rescued+left!=totals:raise ValueError('Original member or taxon count lost during partition')
    return totals,rescued,left


def bucket(a):
    out=a.output;m=json.loads((out/'ex_family_manifest.json').read_text());family=json.loads((a.family_map/'report.json').read_text())
    if m['status']!='building':raise ValueError('Refuse changes to a ready variant')
    if not 1<=a.index<=len(family['buckets']):raise ValueError('Invalid bucket index')
    meta=family['buckets'][a.index-1];b=meta['bucket'];report=out/'build_reports'/('%03d.json'%a.index)
    if report.with_suffix('.done').exists():print(report.read_text());return
    start=time.monotonic();families=u32(a.family_map/b/'raw_family.u32');events=[]
    base_meta=json.loads((a.base/'build_reports'/('%03d.json'%a.index)).read_text())
    if base_meta['bucket']!=b or len(families)!=base_meta['counts']['search']:raise ValueError('Base bucket differs')
    # All expensive SQLite rewrites use local temporary storage; publish only after validation.
    with tempfile.TemporaryDirectory(prefix='hgt_ex_variant_',dir=a.temp_root) as scratch:
        local=Path(scratch)/'mapping.sqlite'
        with sqlite3.connect((a.base/'mapping'/(b+'.sqlite')).resolve().as_uri()+'?mode=ro',uri=True) as source,sqlite3.connect(local) as con:
            source.backup(con);con.execute('PRAGMA journal_mode=OFF');con.execute('PRAGMA synchronous=OFF');con.execute('PRAGMA temp_store=MEMORY')
            update_families(con,families)
            expected=Counter(dict(con.execute('SELECT taxid,COUNT(*) FROM records GROUP BY taxid')))
        totals,rescued,left=partition_fasta(out/'search/subdb'/('sub_'+b+'.faa'),out/'recovered/subdb'/('sub_'+b+'.faa'),out/'exclude/subdb'/('sub_'+b+'.faa'),families,m['nid_namespace'],a.index-1)
        if totals!=expected:raise ValueError('Per-taxid original gene counts changed')
        target=out/'mapping'/(b+'.sqlite');staged=target.with_suffix('.sqlite.tmp');shutil.copyfile(local,staged);staged.replace(target)
    rdir=out/'ex_search_v1'/b;rdir.mkdir(exist_ok=True)
    import array,sys
    keys=array.array('I',(key for key,f in enumerate(families) if not f))
    if sys.byteorder!='little':keys.byteswap()
    with (rdir/'residual_source_keys.u32').open('wb') as f:keys.tofile(f)
    if sum(left.values()):
        run([a.mmseqs,'createdb',out/'exclude/subdb'/('sub_'+b+'.faa'),rdir/'residual','--shuffle',0,'--threads',a.threads,'-v',1],rdir,'residual_createdb',events)
        n=0
        with (rdir/'residual.index').open() as f:
            for n,line in enumerate(f,1):
                if int(line.split()[0])!=n-1:raise ValueError('Residual dense keys changed')
        if n!=sum(left.values()):raise ValueError('Incomplete residual index')
    counts=dict(search=sum(totals.values()),recovered=sum(rescued.values()),exclude=sum(left.values()))
    if counts!=dict(search=meta['raw_records'],recovered=meta['recovered_raw'],exclude=meta['residual_raw']):raise ValueError('Partition differs from global family map')
    result=dict(bucket=b,index=a.index,database_id=m['database_id'],counts=counts,residues=base_meta['residues'],
        raw_records=counts['search'],recovered_raw=counts['recovered'],residual_records=counts['exclude'],
        original_taxa=len(totals),recovered_taxa=len(rescued),residual_taxa=len(left),
        taxon_gene_counts_conserved=True,unique_ids_and_sequences='Unchanged immutable base search view; only SQLite family column replaced',
        base_database_id=m['base_database_id'],wall_s=time.monotonic()-start,commands=events)
    save(report,result);save(rdir/'report.json',result);(rdir/'done').touch();report.with_suffix('.done').touch();print(json.dumps(result),flush=True)


def finalize(a):
    out=a.output;m=json.loads((out/'ex_family_manifest.json').read_text());family=json.loads((a.family_map/'report.json').read_text());reports=[]
    for i,meta in enumerate(family['buckets'],1):
        p=out/'build_reports'/('%03d.json'%i)
        if not p.with_suffix('.done').exists():raise ValueError('Unfinished bucket '+meta['bucket'])
        r=json.loads(p.read_text())
        if r['bucket']!=meta['bucket'] or r['database_id']!=m['database_id'] or not r['taxon_gene_counts_conserved']:raise ValueError('Invalid completed bucket')
        reports.append(r)
    counts={k:sum(r['counts'][k] for r in reports) for k in ['search','recovered','exclude']}
    if counts!=m['counts'] or counts['search']!=counts['recovered']+counts['exclude']:raise ValueError('Global partition not conserved')
    for pool in ['recovered','exclude']:
        (out/pool/'subdb/subdb_list.txt').write_text(''.join('%s\t%d\n'%(r['bucket'],r['counts'][pool]) for r in reports if r['counts'][pool]))
    search=out/'ex_search_manifest.json'
    if not search.exists():save(search,dict(schema=1,status='ready',database_id=m['database_id'],route_id=str(uuid.uuid4()),
        route='MSA-derived family profiles -> all original members; residual ungapped candidates -> selected-sst',family_count=m['qualified_families'],buckets=reports))
    m.update(status='ready',source_conserved=True,taxon_gene_counts_conserved=True,buckets=len(reports),ready_time=time.strftime('%Y-%m-%dT%H:%M:%S%z'))
    save(out/'ex_family_manifest.json',m);(out/'partition.done').touch();print(json.dumps(m),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['init','bucket','finalize'])
    p.add_argument('--base',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--family-map',type=Path,required=True)
    p.add_argument('--index',type=int,default=int(os.environ.get('LSB_JOBINDEX','0')));p.add_argument('--threads',type=int,default=8)
    p.add_argument('--mmseqs',default='mmseqs');p.add_argument('--temp-root',type=Path)
    args=p.parse_args()
    for tool_name in ("mmseqs", "diamond", "hmmpress", "hmmbuild"):
        if hasattr(args,tool_name):setattr(args,tool_name,bundled_tool(getattr(args,tool_name)))
    {'init':initialize,'bucket':bucket,'finalize':finalize}[args.action](args)
