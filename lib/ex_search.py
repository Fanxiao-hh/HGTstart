"""EX search cascade: s6 family gate, broad residual screen, selected-sst search.

The family gate and the residual screen are candidate generators. Only the
selected formal engine produces step2 hits. All source joins use numeric keys.
"""
import array
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import shutil
import sqlite3
import struct
import subprocess
import sys
import threading
import time
from mmseqs_records import MMseqsData, fasta_records

PARAMETERS = dict(version=7, recovered_s=6, recovered_evalue=1e-5,
                  recovered_candidate_evalue=100,
                  recovered_max_seqs=200000, residual_max_seqs=200000,
                  residual_min_ungapped_score=15, formal_evalue=1e-5,
                  formal_maxhits='min(max(50,N//10),10000)', query_batch_size=4,
                  residual_cap_policy='retain_ranked_candidates',
                  candidate_storage='numeric_subdb_view', recovered_target='profile',
                  recovered_kmer=5, recovered_workflow='official_exhaustive_native',
                  recovered_query_batch_size=250)


def load_manifest(db):
    p=Path(db)/'ex_search_manifest.json'
    if not p.is_file():
        raise RuntimeError('EX cascade indices missing: run tools/build_ex_search.py before step0: '+str(p))
    m=json.loads(p.read_text());base=json.loads((Path(db)/'ex_family_manifest.json').read_text())
    if m.get('schema')!=1 or m.get('status')!='ready' or m['database_id']!=base['database_id']:
        raise RuntimeError('EX cascade indices incomplete or belong to another database')
    pp=Path(db)/'ex_profile_manifest.json'
    if not pp.is_file():raise RuntimeError('Real EX family profiles missing: complete tools/build_ex_profiles.py before step0: '+str(pp))
    profiles=json.loads(pp.read_text())
    if profiles.get('schema')!=1 or profiles.get('status')!='ready' or profiles.get('database_id')!=base['database_id']:
        raise RuntimeError('EX profile library incomplete or belongs to another database')
    if profiles.get('classifier')!='mmseqs_profile_s6' or profiles.get('mmseqs_dbtype')!=2:
        raise RuntimeError('EX classifier requires a real MMseqs profile database')
    m['profiles']=profiles;m['profile_route_id']=profiles['profile_route_id']
    return m


def atomic_json(path, value):
    path=Path(path);tmp=path.with_name(path.name+'.%d.%d.tmp'%(os.getpid(),threading.get_ident()))
    tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)


def find_tool(name):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lib"))
    from vendor_tools import find_tool as bundled_tool
    return bundled_tool(name)


class Runner:
    def __init__(self, root):
        self.root=Path(root);self.root.mkdir(parents=True,exist_ok=True)
        self.events=[];self.lock=threading.Lock();self.counter=0
    def __call__(self, cmd, stage):
        cmd=list(map(str,cmd));start=time.monotonic()
        with self.lock:
            n=self.counter;self.counter+=1;event=dict(command=cmd,stage=stage);self.events.append(event)
        with (self.root/('%05d.log'%n)).open('w') as log:
            r=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
        event.update(wall_s=time.monotonic()-start,returncode=r.returncode)
        if r.returncode:
            raise RuntimeError('EX '+stage+' failed: '+' '.join(cmd)+'\n'+(self.root/('%05d.log'%n)).read_text()[-6000:])


def u32(path):
    values=array.array('I');raw=Path(path).read_bytes();values.frombytes(raw)
    if sys.byteorder!='little':values.byteswap()
    return values


def prefilter_records(prefix):
    """Yield numeric query key and (numeric target key, score, diagonal) records."""
    prefix=Path(prefix)
    with MMseqsData(prefix) as data,Path(str(prefix)+'.index').open() as index:
        for line in index:
            key,off,size=map(int,line.split())
            rows=[]
            for entry in data[off:off+size].rstrip(b'\x00\n').splitlines():
                f=entry.split()
                if f:rows.append((int(f[0]),f[1].decode(),f[2].decode()))
            yield key,rows


def native_profile_view(source, folder):
    """Link only native profile records and headers, excluding the k-mer index.

    MMseqs automatically discovers adjacent .idx files. An isolated view makes
    the official exhaustive workflow read dbtype2 records on both Mac/Linux.
    No profile bytes are copied and the published database stays read-only.
    """
    source=Path(source).absolute();folder=Path(folder)
    actual_type=struct.unpack('<I',Path(str(source)+'.dbtype').read_bytes())[0]&0xffff
    if actual_type!=2:
        raise RuntimeError('EX target is not a profile DB (expected MMseqs dbtype2, got '+str(actual_type)+')')
    allowed=re.compile(re.escape(source.name)+r'(?:\.\d+|\.index|\.dbtype|\.lookup|\.source|_h(?:\.\d+|\.index|\.dbtype)?)?')
    files=sorted(p for p in source.parent.glob(source.name+'*') if allowed.fullmatch(p.name) and p.is_file())
    names={p.name for p in files}
    for suffix in ('.index','.dbtype','_h.index','_h.dbtype'):
        if source.name+suffix not in names:raise RuntimeError('Missing native profile component: '+str(source)+suffix)
    for prefix in (source.name,source.name+'_h'):
        if prefix not in names and not any(re.fullmatch(re.escape(prefix)+r'\.\d+',n) for n in names):
            raise RuntimeError('Missing native profile data: '+prefix)
    folder.mkdir()  # A stale or partial view must never be silently reused.
    for path in files:(folder/path.name).symlink_to(path.resolve())
    return folder/source.name,[dict(name=p.name,bytes=p.stat().st_size) for p in files]


def gate(query, db, out, threads, run):
    """Search actual MSA-derived MMseqs profiles, never representative sequences."""
    start=time.monotonic();out=Path(out);out.mkdir(parents=True,exist_ok=True)
    manifest=load_manifest(db);mm=find_tool('mmseqs');source=Path(db)/manifest['profiles']['mmseqs_profile_db']
    records=list(fasta_records(Path(query)));qids=[h.decode().split()[0] for h,s in records]
    if len(qids)!=len(set(qids)):raise ValueError('Query IDs must be unique')
    target,native_files=native_profile_view(source,out/'native_profiles')
    batches=[];batch_size=PARAMETERS['recovered_query_batch_size']
    with (out/'hits.tsv').open('w') as merged:
        for pos in range(0,len(records),batch_size):
            part=out/('batch%05d'%(pos//batch_size));part.mkdir();qfa=part/'query.faa';qdb=part/'query'
            chunk=records[pos:pos+batch_size];members=set(qids[pos:pos+batch_size]);begin=time.monotonic()
            qfa.write_bytes(b''.join(b'>'+h+b'\n'+s+b'\n' for h,s in chunk))
            run([mm,'createdb',qfa,qdb,'--shuffle','0','-v','1'],'gate_query_index')
            run([mm,'search',qdb,target,part/'result',part/'tmp','--exhaustive-search','1',
                 '-s',PARAMETERS['recovered_s'],'-k',PARAMETERS['recovered_kmer'],
                 '-e',PARAMETERS['recovered_candidate_evalue'],'--max-seqs',PARAMETERS['recovered_max_seqs'],
                 '--threads',threads,'-v','2'],'recovered_profile_s6')
            run([mm,'convertalis',qdb,target,part/'result',part/'hits.tsv','--format-output','query,target,evalue,bits',
                 '--threads',threads,'-v','1'],'gate_convert')
            with (part/'hits.tsv').open() as stream:
                for line in stream:
                    if line.split('\t',1)[0] not in members:raise ValueError('Profile hit outside query batch')
                    merged.write(line)
            batches.append(dict(query_start=pos,query_count=len(chunk),wall_s=time.monotonic()-begin))
    values={q:dict(families=[],classification_families=[],family='NA',tied_best_families=[],
                   family_hit_counts={},candidate_family_hit_counts={}) for q in qids}
    scores={};families={q:set() for q in values};above_candidate_threshold=0
    with (out/'hits.tsv').open() as f:
        for line in f:
            q,t,e,b=line.rstrip('\n').split('\t');match=re.fullmatch(r'EXF(\d+)',t)
            if not match or q not in values:raise ValueError('Invalid gate identifier: '+line)
            # The inverted profile workflow rescales statistics and swaps the
            # alignments. Apply our thresholds to the final reported E-value,
            # not just to the command-line threshold before that conversion.
            if float(e)>PARAMETERS['recovered_candidate_evalue']:
                above_candidate_threshold+=1
                continue
            family=int(match.group(1));label='EXF%09d'%family;families[q].add(family)
            d=values[q];d['candidate_family_hit_counts'][label]=d['candidate_family_hit_counts'].get(label,0)+1
            # Weak profile evidence is only a retrieval candidate. It cannot
            # assign an EX family used by the downstream paralog grouping.
            if float(e)>PARAMETERS['recovered_evalue']:continue
            d['family_hit_counts'][label]=d['family_hit_counts'].get(label,0)+1
            d['classification_families'].append(family)
            score=(float(b),-float(e))
            if q not in scores or score>scores[q]:scores[q]=score;d['tied_best_families']=[label]
            elif score==scores[q] and label not in d['tied_best_families']:d['tied_best_families'].append(label)
    for q,d in values.items():
        d['families']=sorted(families[q]);d['classification_families']=sorted(set(d['classification_families']));ties=d['tied_best_families']
        if len(ties)==1:d['family']=ties[0]
        count=sum(d['candidate_family_hit_counts'].values())
        if count>=PARAMETERS['recovered_max_seqs']:
            # Never publish a silently capped family assignment as a complete gate.
            raise RuntimeError('Recovered s6 gate reached candidate cap for '+q+'; increase cap and rerun')
    result=dict(route_id=manifest['route_id'],profile_route_id=manifest['profile_route_id'],
                target_type='mmseqs_profile_dbtype2',query_sha256=hashlib.sha256(Path(query).read_bytes()).hexdigest(),
                parameters=PARAMETERS,wall_s=time.monotonic()-start,queries=values,
                native_files=native_files,native_bytes=sum(p['bytes'] for p in native_files),
                profile_view='symlinks_without_kmer_index',profile_copy_bytes=0,batches=batches,
                hits_above_candidate_threshold=above_candidate_threshold)
    atomic_json(out/'gate_families.json',result);return result


def sql_rows(con, keys):
    keys=sorted(keys)
    for pos in range(0,len(keys),400):
        chunk=keys[pos:pos+400]
        yield from con.execute('SELECT source_key,nid,family,sha256,offset,length FROM records WHERE source_key IN ('+','.join('?' for _ in chunk)+')',chunk)


def family_members(con, families):
    result={f:set() for f in families};families=sorted(families)
    for pos in range(0,len(families),400):
        chunk=families[pos:pos+400]
        for fam,key in con.execute('SELECT family,source_key FROM records WHERE family IN ('+','.join('?' for _ in chunk)+')',chunk):
            result[fam].add(key)
    return result


def extract_candidates(con, source, keys, output):
    ordered=[];nid_keys={}
    with Path(source).open('rb') as f,Path(output).open('wb') as out:
        for key,nid,family,sha,offset,length in sql_rows(con,keys):
            f.seek(offset);raw=f.read(length);head,seq=raw.split(b'\n',1)
            if head!=b'>'+nid.encode() or hashlib.sha256(b''.join(seq.split())).hexdigest()!=sha:
                raise ValueError('EX numeric mapping/SHA256 mismatch: '+nid)
            out.write(raw);ordered.append(key);nid_keys[nid]=key
    if len(ordered)!=len(keys):raise ValueError('Missing numeric source keys')
    return ordered,nid_keys


def candidate_view(run, mm, full, keys, prefix):
    """Select immutable original numeric keys without copying protein records."""
    prefix=Path(prefix);key_file=prefix.with_name(prefix.name+'_keys.txt')
    with key_file.open('w') as f:
        for key in sorted(keys):f.write(str(key)+'\n')
    run([mm,'createsubdb',key_file,full,prefix,'--subdb-mode','1','-v','1'],'candidate_view')
    if not Path(str(prefix)+'_h.index').is_file():
        run([mm,'createsubdb',key_file,str(full)+'_h',str(prefix)+'_h',
             '--subdb-mode','1','-v','1'],'candidate_header_view')
    # Reject missing, duplicate or renumbered keys before a formal search.
    missing=set(keys)
    with Path(str(prefix)+'.index').open() as f:
        for line in f:
            key=int(line.split()[0])
            if key not in missing:raise ValueError('Unexpected or duplicate candidate source key: '+str(key))
            missing.remove(key)
    if missing:raise ValueError('Missing candidate source keys: '+str(len(missing)))
    return prefix


def hit_source_keys(con, nids):
    """Resolve only returned hits, rather than millions of candidate headers."""
    nids=sorted(set(nids));result={}
    for pos in range(0,len(nids),400):
        chunk=nids[pos:pos+400]
        for nid,key in con.execute('SELECT nid,source_key FROM records WHERE nid IN ('+
                                   ','.join('?' for _ in chunk)+')',chunk):result[nid]=key
    if len(result)!=len(nids):raise ValueError('Unmapped formal target ID')
    return result


def residual_candidates(rows, raw_keys, cap):
    """Keep the calibrated broad candidate set and record saturation separately.

    Reaching the cap does not imply all other sequences in the bucket are hits.
    This remains an empirical filter; saturation is exposed in route reports.
    """
    return {int(raw_keys[t]) for t,s,d in rows},len(rows)>=cap


def formal_mmseqs(run, mm, qdb, candidate_db, full, out, work, threads, k):
    """Same ungapped -> SW stages as formal MMseqs search.

    The subset retains original numeric keys. Align against the original full
    target DB so E-values retain the full search size, with no key renumbering.
    """
    run([mm,'ungappedprefilter',qdb,candidate_db,work/'formal_pref','--max-seqs',k,
         '--threads',threads,'-v','1'],'formal_mmseqs_prefilter')
    run([mm,'align',qdb,full,work/'formal_pref',work/'formal_result','-e',PARAMETERS['formal_evalue'],
         '-a','1','--threads',threads,'-v','1'],'formal_mmseqs_align')
    run([mm,'convertalis',qdb,full,work/'formal_result',out,'--format-mode','2',
         '--threads',threads,'-v','1'],'formal_convert')


def search(query, db, root, engine, threads, gate_json=None, gate_only=False):
    start=time.monotonic();usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    root=Path(root);root.mkdir(parents=True,exist_ok=True);db=Path(db);m=load_manifest(db)
    run=Runner(root/'commands');records=list(fasta_records(Path(query)))
    qids=[h.decode().split()[0] for h,s in records]
    if len(qids)!=len(set(qids)):raise ValueError('Query IDs must be unique')
    if gate_json:
        gated=json.loads(Path(gate_json).read_text())
        if gated['route_id']!=m['route_id'] or gated.get('profile_route_id')!=m['profile_route_id'] or gated['parameters']!=PARAMETERS:raise ValueError('Stale gate cache')
        if not set(qids)<=set(gated['queries']):raise ValueError('Query missing from s6 gate')
    else:gated=gate(query,db,root/'gate',threads,run)
    if gate_only:
        atomic_json(root/'commands.json',run.events);return gated
    mm=find_tool('mmseqs');qdb=root/'screen_query'
    run([mm,'createdb',query,qdb,'--shuffle','0','-v','1'],'screen_query_index')
    # Keep related queries together and bound candidate unions by batches of four.
    ordered=sorted(range(len(qids)),key=lambda i:(gated['queries'][qids[i]]['families'],i))
    batches=[ordered[i:i+PARAMETERS['query_batch_size']] for i in range(0,len(ordered),PARAMETERS['query_batch_size'])]
    for q in qids:(root/q).mkdir(exist_ok=True)
    workers=max(1,min(len(m['buckets']),max(1,threads//min(8,threads))))
    per_threads=max(1,threads//workers)

    def one(meta):
        begin=time.monotonic();b=meta['bucket'];work=root/'buckets'/b;work.mkdir(parents=True,exist_ok=True)
        full=db/'search/subdb'/('sub_'+b+'.faa');screen=db/'ex_search_v1'/b
        residual={q:set() for q in qids};capped=set();cap=PARAMETERS['residual_max_seqs']
        if meta['residual_records']:
            run([mm,'ungappedprefilter',qdb,screen/'residual',work/'residual_pref',
                 '--max-seqs',cap,'--min-ungapped-score',PARAMETERS['residual_min_ungapped_score'],
                 '--threads',per_threads,'-v','1'],'residual_screen')
            raw_keys=u32(screen/'residual_source_keys.u32')
            for qkey,rows in prefilter_records(work/'residual_pref'):
                q=qids[qkey]
                residual[q],saturated=residual_candidates(rows,raw_keys,cap)
                if saturated:capped.add(q)
        all_families=set(f for q in qids for f in gated['queries'][q]['families'])
        info={};outputs={q:[] for q in qids}
        with closing(sqlite3.connect((db/'mapping'/(b+'.sqlite')).resolve().as_uri()+'?mode=ro',uri=True)) as con:
            members=family_members(con,all_families)
            candidates={}
            for q in qids:
                recovered=set().union(*(members[f] for f in gated['queries'][q]['families'])) if gated['queries'][q]['families'] else set()
                candidates[q]=recovered|residual[q]
                info[q]=dict(recovered_candidates=len(recovered),residual_candidates=len(residual[q]),
                             total_candidates=len(candidates[q]),residual_cap_reached=q in capped,
                             residual_cap_fallback=False,formal_hits=0)
            for bi,batch in enumerate(batches):
                batch_q=[qids[i] for i in batch];union=set().union(*(candidates[q] for q in batch_q))
                if not union:continue
                part=work/('batch%d'%bi);part.mkdir();candidate=part/'candidates.faa';qfa=part/'query.faa'
                subset=candidate_view(run,mm,str(full)+'.mmseqs',union,part/'candidate_view')
                if engine!='mmseqs':
                    run([mm,'convert2fasta',subset,candidate,'-v','1'],'candidate_fasta')
                for q in batch_q:info[q]['batch_union_candidates']=len(union)
                with qfa.open('wb') as f:
                    for i in batch:f.write(b'>'+records[i][0]+b'\n'+records[i][1]+b'\n')
                k=min(max(50,meta['raw_records']//10),10000);out=part/'hits.tsv'
                if engine=='diamond':
                    diamond=find_tool('diamond')
                    run([diamond,'makedb','--in',candidate,'--db',part/'target','--threads',per_threads],'candidate_index')
                    run([diamond,'blastp','--query',qfa,'--db',part/'target','--out',out,
                         '--sensitive','--evalue',PARAMETERS['formal_evalue'],'--max-target-seqs',k,
                         '--dbsize',meta['residues'],'--threads',per_threads,'--outfmt','6',
                         'qseqid','qlen','sseqid','slen','pident','length','evalue','bitscore'],'formal_diamond')
                elif engine=='mmseqs':
                    run([mm,'createdb',qfa,part/'query','--shuffle','0','-v','1'],'formal_query_index')
                    formal_mmseqs(run,mm,part/'query',subset,str(full)+'.mmseqs',out,part,per_threads,k)
                elif engine=='blastp':
                    import blast_safe
                    target_pref=str(part/'target')
                    run(blast_safe.prepare_makeblastdb(find_tool('makeblastdb'),candidate,target_pref,'prot'),'candidate_index')
                    run([find_tool('blastp'),'-query',qfa,'-db',blast_safe.blast_db_prefix(target_pref),'-out',out,
                         '-evalue',PARAMETERS['formal_evalue'],'-max_target_seqs',k,'-dbsize',meta['residues'],
                         '-num_threads',per_threads,'-outfmt','6 qseqid qlen sseqid slen pident length evalue bitscore'],'formal_blastp')
                else:raise ValueError('Unsupported formal engine '+engine)
                lines=out.read_text().splitlines(keepends=True)
                nid_keys=hit_source_keys(con,(line.rstrip('\n').split('\t')[1 if engine=='mmseqs' else 2] for line in lines))
                for line in lines:
                    fields=line.rstrip('\n').split('\t');q=fields[0];nid=fields[1 if engine=='mmseqs' else 2]
                    if q not in batch_q or nid_keys[nid] not in union:raise ValueError('Formal hit outside requested candidate batch')
                    if nid_keys[nid] in candidates[q]:outputs[q].append(line)
        for q in qids:
            (root/q/(b+'.tsv')).write_text(''.join(outputs[q]));info[q]['formal_hits']=len(outputs[q])
        report=dict(bucket=b,wall_s=time.monotonic()-begin,raw_records=meta['raw_records'],queries=info)
        atomic_json(work/'report.json',report);return report
    try:
        with ThreadPoolExecutor(max_workers=workers) as pool:bucket_reports=list(pool.map(one,m['buckets']))
    finally:atomic_json(root/'commands.json',run.events)
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    report=dict(schema=1,route_id=m['route_id'],profile_route_id=m['profile_route_id'],parameters=PARAMETERS,engine=engine,threads=threads,
                wall_s=time.monotonic()-start,child_cpu_s=after.ru_utime+after.ru_stime-usage.ru_utime-usage.ru_stime,
                global_gate_reused=bool(gate_json),buckets=bucket_reports,
                caveat='Candidate filtering is empirical, not guaranteed lossless. Residual cap saturation is reported without whole-bucket expansion; s6 gate cap is an error.')
    atomic_json(root/'route_report.json',report);return gated
