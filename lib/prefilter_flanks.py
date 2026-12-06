"""Assembly-level pre-tree screen for sequence targets with genomic coordinates."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import sqlite3
import shutil
import tempfile
from bisect import bisect_left
from pathlib import Path
from types import SimpleNamespace

from flank_votes import POLICY, merged_vote, vote as sprot_vote
import contig_flanks
import flank_swissprot as swiss
import flanking_cases as fc
from flank_hits import add_sampling_options, best_hits, consensus_taxid
from genomic_context import read_gene_locations


def global_cache_path(args, folder):
    """Project-global Swiss-Prot hit cache; sequence SHA256 is the identity key.

    The per-assembly --workdir (gate/F0XX) sits inside one shared project root;
    the cache lives one level up so every assembly/case/part reuses identical
    sequences instead of re-searching Swiss-Prot (user-intended design).
    """
    if getattr(args, 'shared_cache_dir', None):
        return Path(args.shared_cache_dir).resolve() / 'swissprot_evidence.sqlite3'
    # folder is always a part dir (workdir/partNNNN) here; two levels up is the
    # shared project root (e.g. gate/ above the per-assembly gate/F0XX dirs).
    return Path(folder).resolve().parent.parent / 'swissprot_evidence.sqlite3'


def open_global_cache(path):
    conn = sqlite3.connect(str(path), timeout=30)
    conn.execute('PRAGMA journal_mode=WAL')
    conn.execute('PRAGMA busy_timeout=30000')
    conn.execute('CREATE TABLE IF NOT EXISTS hits(source TEXT, sha256 TEXT, protein TEXT, data TEXT, policy TEXT, db_stamp TEXT, host TEXT, PRIMARY KEY(source, sha256))')
    conn.execute('CREATE TABLE IF NOT EXISTS hit_engine(source TEXT, sha256 TEXT, engine TEXT, PRIMARY KEY(source, sha256))')
    conn.execute('CREATE TABLE IF NOT EXISTS previous_swiss(sha256 TEXT PRIMARY KEY, data TEXT)')
    return conn


def load_global_swiss(conn, policy, db_stamp):
    """sha256 -> (record, host); entries with a different policy/db are ignored."""
    found = {}
    for sha, data, pol, stamp, host in conn.execute(
            "select sha256,data,policy,db_stamp,host from hits where source='swiss'"):
        if pol != policy or stamp != db_stamp:
            continue
        found[sha] = (json.loads(data), host)
    return found


def materialize_swiss(proteins, sequences, sha_of, found, host_id, rank):
    """Per-protein Swiss votes from cached raw hits; other hosts recompute locally."""
    out = {}
    for p in proteins:
        if p in out or p not in sequences:
            continue
        sha = sha_of.get(p)
        if not sha or sha not in found:
            continue
        record, host = found[sha]
        if host == str(host_id):
            out[p] = record
        elif 'raw_hits' in record:
            out[p] = sprot_vote(record['raw_hits'], str(host_id), rank,
                                record.get('truncated_at'))
    return out

def walk(order, center, step, required, target_positions, status, circular=False):
    """Return a decisive call or the next locus whose evidence is needed."""
    hits=0
    budget=(len(order)-1)//2 if circular else len(order)
    for pos in contig_flanks.outward(order,center,step,budget,circular):
        if pos in target_positions:
            # This locus may join the final candidate block. Its outside
            # boundary is unknown until tree inference.
            return 'defer_adjacent_target',None
        state=status(pos)
        if state=='unknown':return 'search',pos
        if state=='foreign':return 'foreign',pos
        if state=='same':
            hits+=1
            if hits==required:return 'pass',None
        elif state=='missing_protein':return 'defer_missing_protein',None
        elif state!='unclassified':raise ValueError('Unknown flank status '+state)
    return 'insufficient_classified',None

def thin_search(ids, proteins, args, folder, rank_of=None):
    rank_of = rank_of or swiss.rank_reader(args.db,args.txr)
    tmp=tempfile.mkdtemp(dir=folder,prefix='thin-')
    try:
        (Path(tmp)/'filesdir').mkdir()
        settings=SimpleNamespace(file=args.fl,database=args.db,taxid=int(args.id),workdir=tmp,
                                 searchtool="mmseqs",**fc.sampling(args))
        items=[(p,f'n__{i}@@{args.id}','ONDEMAND') for i,p in enumerate(ids)]
        seqs={nid:proteins[p] for p,nid,_ in items}
        fc.run_search_cases(settings,items,seqs,fc.local_config(args.th, jobs=min(len(items) or 1, getattr(args, 'pj', 1))))
        result={}
        for p,nid,_ in items:
            quality_path=Path(tmp)/'filesdir'/(nid+'_2refseq_quality.json')
            quality=json.loads(quality_path.read_text()) if quality_path.is_file() else None
            if quality and quality.get('status')=='unassessed':
                call=dict(bits=None,taxids=[],status='unassessed',quality=quality)
            else:
                call=merged_vote(Path(tmp)/'filesdir',nid,args.id,rank_of)
            if call is None:raise RuntimeError('Missing thin round-two result for '+p)
            result[p]=(call['bits'],call['taxids'])
            if getattr(args, 'vote_paths', None):
                path=args.vote_paths[p]
                tmp_path=path.with_suffix('.votes.tmp')
                tmp_path.write_text(json.dumps(call))
                tmp_path.replace(path)
    except BaseException:
        print("[flank] preserved thin batch:",tmp,flush=True)
        raise
    shutil.rmtree(tmp)
    return result

def geometry(args,folder):
    """Cache immutable physical neighborhoods once per assembly for all workers."""
    def stamp(p):
        p=Path(p).resolve(strict=True); st=p.stat()
        return [str(p),st.st_size,st.st_mtime_ns]
    sp=Path(args.db)/'routinedatabase/uniprot/uniprot_sprot.dmnd'
    key=dict(vote_policy=POLICY,inputs=[stamp(p) for p in (args.fl,args.gnm,args.gff3,args.target)],database=fc.database_stamp(args.db),
             swiss=stamp(sp) if sp.is_file() else None, host=args.id,rank=args.txr,n=args.flank_n,
             sampling=fc.sampling(args),sst=args.sst,shards=args.shards,policy='contig10-early-circular-v2')
    if args.contig_gap_n != 10:
        key['contig_gap_n']=args.contig_gap_n
    manifest=folder/'configuration.json'
    snapshot=folder/'geometry.json.gz'
    with (folder/'geometry.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if manifest.exists() and json.loads(manifest.read_text())!=key:
            raise ValueError('Changed flank inputs or parameters: use a fresh output directory')
        if not snapshot.exists():
            tmp=manifest.with_suffix('.tmp')
            tmp.write_text(json.dumps(key,sort_keys=True));tmp.replace(manifest)
            annotation=contig_flanks.annotate(args.gff3,args.gnm,folder,args.contig_gap_n)
            loc=read_gene_locations(annotation)
            targets=[l.split()[0] for l in Path(args.target).read_text().splitlines() if l.strip() and not l.startswith('#')]
            if len(targets)!=len(set(targets)):raise ValueError('Duplicate targets in assembly')
            info={}; segments=[];lookup={}
            for g in targets:
                chrom=loc['genechrom'].get(g)
                if chrom is None:
                    info[g]=['',0,-1,-1,-1,'defer_unresolved_location',False];continue
                pos=loc['genelocationt'][chrom][g]
                order=loc['contig_by_pos'][chrom][pos]
                physical=(chrom,order[0])
                if physical not in lookup:
                    lookup[physical]=len(segments)
                    segments.append([loc['position_proteins'][chrom][j] for j in order])
                i=contig_flanks.offset(loc,chrom,order,pos);right=len(order)-i-1
                ring=chrom in loc['contig_rings']
                available=(len(order)-1)//2 if ring else min(i,right)
                why=('spans_N_gap' if (chrom,pos) in loc['contig_gap_loci'] else
                     'insufficient_physical' if available<args.flank_n else '')
                info[g]=[chrom,pos,i,right,lookup[physical],why,ring]
            tmp=snapshot.with_suffix('.tmp')
            with gzip.open(tmp,'wt',compresslevel=1) as out:json.dump([info,segments],out,separators=(',',':'))
            tmp.replace(snapshot)
    with gzip.open(snapshot,'rt') as f:return json.load(f)

def run(args,parent):
    info,segments=geometry(args,parent)
    folder=parent/('part%04d'%args.shard);folder.mkdir(exist_ok=True)
    with (folder/'lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if not (folder/'DONE').exists():screen(args,folder,info,segments)

def screen(args,folder,info,segments):
    ordered=sorted(info,key=lambda g:(info[g][4],info[g][2],g))
    start=(args.shard-1)*len(ordered)//args.shards
    targets=ordered[start:args.shard*len(ordered)//args.shards]
    occupied={};by_id={};result={};details={}
    rings=set()
    for g,(chrom,pos,i,right,seg,why,ring) in info.items():
        if ring:rings.add(seg)
        if seg>=0:occupied.setdefault(seg,set()).add(i)
    for g in targets:
        chrom,pos,i,right,seg,why,ring=info[g]
        each=(len(segments[seg])-1)//2 if ring else None
        details[g]=(chrom,pos,each if ring else i,each if ring else right)
        if why:result[g]=why
        else:by_id[g]=(seg,i)
    proteins_at=segments
    swiss_hits={};thin={}
    # Legacy per-part cache (older runs): keep reading it for resume; new runs
    # write the project-global SHA-keyed cache below instead.
    legacy=folder/'evidence.sqlite3'
    if legacy.is_file():
        cache=sqlite3.connect(legacy)
        cache.execute('CREATE TABLE IF NOT EXISTS hits(source TEXT, protein TEXT, data TEXT, PRIMARY KEY(source,protein))')
        # Old checkpoints predate engine provenance. Preserve every validated hit.
        cache.execute('CREATE TABLE IF NOT EXISTS hit_engine(source TEXT,protein TEXT,engine TEXT,PRIMARY KEY(source,protein))')
        for src,p,v in cache.execute('select source,protein,data from hits'):
            (swiss_hits if src=='swiss' else thin)[p]=json.loads(v)
        # Re-evaluate old Swiss failures with the new engine. Positive calls and
        # costly thin results remain usable; retain the original evidence on disk.
        cache.execute('CREATE TABLE IF NOT EXISTS previous_swiss(protein TEXT PRIMARY KEY,data TEXT)')
        with cache:
            for protein,raw in cache.execute("select h.protein,h.data from hits h left join hit_engine e using(source,protein) where h.source='swiss' and e.engine is null"):
                if swiss_hits[protein]['reason']!='same':
                    cache.execute('insert or ignore into previous_swiss values(?,?)',(protein,raw))
                    del swiss_hits[protein]
        cache.close()
    # Project-global Swiss-Prot cache keyed by sequence SHA256 (user design:
    # an identical sequence is searched once for the whole project, not once per
    # assembly part). Only the raw top hits are cached; the host-relative vote is
    # recomputed per assembly so correctness never depends on another host.
    db_stamp=json.dumps(fc.database_stamp(args.db),sort_keys=True)
    gc=open_global_cache(global_cache_path(args,folder))
    with gc:
        for sha,raw in gc.execute("select h.sha256,h.data from hits h left join hit_engine e on e.source=h.source and e.sha256=h.sha256 where h.source='swiss' and e.engine is null"):
            if json.loads(raw).get('reason')!='same':
                gc.execute('insert or ignore into previous_swiss values(?,?)',(sha,raw))
                gc.execute('delete from hits where source=? and sha256=?',('swiss',sha))
        gc.commit()
    global_swiss=load_global_swiss(gc,POLICY,db_stamp)
    from flank_resume import recover
    recovered=recover(folder,args,thin)
    if recovered:
        with cache:
            for protein,(value,engine) in recovered.items():
                cache.execute('insert into hits values(?,?,?)',('thin',protein,json.dumps(value)))
                cache.execute('insert or replace into hit_engine values(?,?,?)',('thin',protein,engine))
                thin[protein]=value
        print('[flank] adopted %d verified per-protein receipts'%len(recovered),flush=True)
    def save(src,records,store):
        if src=='swiss':
            with gc:
                for p,h in records.items():
                    sha=sha_of.get(p)
                    if not sha:
                        continue
                    gc.execute('insert or replace into hits values(?,?,?,?,?,?,?)',
                               (src,sha,p,json.dumps(h,sort_keys=True),POLICY,db_stamp,
                                str(h.get('host') or args.id)))
                    gc.execute('insert or replace into hit_engine values(?,?,?)',
                               (src,sha,'mmseqs'))
                gc.commit()
        if legacy.exists():
            with sqlite3.connect(legacy) as cache:
                cache.execute('CREATE TABLE IF NOT EXISTS hits(source TEXT, protein TEXT, data TEXT, PRIMARY KEY(source,protein))')
                cache.executemany('insert or replace into hits values(?,?,?)',[(src,p,json.dumps(h)) for p,h in records.items()])
        store.update(records)
    from functools import lru_cache
    @lru_cache(maxsize=1)
    def reader():return swiss.rank_reader(args.db,args.txr)
    def rank(tid):return reader()(tid)
    if by_id and rank(args.id) in (None,"","NA","N/A"):
        raise ValueError("Host taxonomy unresolved at requested rank: "+args.id)
    decisive={}
    sequences={}
    active_segments={seg for seg,i in by_id.values()}
    all_proteins={p for seg in active_segments for ids in segments[seg] for p in ids}
    sequences.update(swiss.sequences(args.fl,all_proteins))
    sha_of={p:hashlib.sha256(seq.encode()).hexdigest() for p,seq in sequences.items()}
    swiss_hits.update(materialize_swiss(all_proteins,sequences,sha_of,global_swiss,args.id,rank))
    def status(chrom,pos):
        genes=proteins_at[chrom][pos]
        if not genes or any(g not in sequences for g in genes):return 'missing_protein'
        if any(p not in swiss_hits for p in genes):return 'unknown'
        if all(swiss_hits[p]['reason']=='same' for p in genes):return 'same'
        if any(p not in thin for p in genes):return 'unknown'
        if any(thin[p][0] is None for p in genes):return 'missing_protein'
        score=max(thin[p][0] for p in genes)
        taxa={t for p in genes if thin[p][0]==score for t in thin[p][1]}
        if not taxa:return 'unclassified'
        best=consensus_taxid(taxa,rank(args.id),rank)
        return ('same' if rank(best)==rank(args.id) else 'foreign') if best else 'unclassified'
    while by_id:
        front=set()
        for g,(chrom,pos) in list(by_id.items()):
            order=range(len(segments[chrom]))
            sides=[walk(order,pos,d,args.flank_n,occupied[chrom],lambda k:status(chrom,k),chrom in rings) for d in (-1,1)]
            rejected=next((s for s,p in sides if s in ('foreign','insufficient_classified')),None)
            pending=[(chrom,p) for s,p in sides if s=='search']
            if rejected:
                result[g]=rejected
                side,k=next((side,k) for side,(why,k) in zip(('left','right'),sides) if why==rejected)
                decisive[g]=(side,','.join(proteins_at[chrom][k]) if k is not None else '')
            elif pending:front.update(pending);continue
            else:result[g]=next((s for s,p in sides if s!='pass'),'pass')
            del by_id[g]
        if not front:break
        needed={p for c,i in front for p in proteins_at[c][i] if p not in swiss_hits}
        if needed:
            hits=swiss.search({p:(args.id,sequences[p]) for p in sorted(needed)},args.db,args.th,folder,rank,getattr(args,"pj",1),with_raw=True)
            save('swiss',hits,swiss_hits)
            # Re-evaluate all targets before allocating any thin searches.
            continue
        # The ordinary query family owns thin confirmation after hU/delta.
        for g in list(by_id):
            result[g]='defer_thin'
            del by_id[g]
        break
    gc.close()
    from collections import Counter
    with (folder/'targets.pass.txt').open('w') as keep,gzip.open(folder/'targets.audit.tsv.gz','wt') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n')
        w.writerow(['protein','scaffold','locus_index','left_coding','right_coding','status','decisive_side','flank_proteins'])
        for g in targets:
            state=result[g]
            if state=='pass' or state.startswith('defer_'):print(g,file=keep)
            w.writerow([g,*details.get(g,('','','','')),state,*decisive.get(g,('',''))])
    (folder/'summary.json').write_text(json.dumps(dict(targets=len(targets),counts=Counter(result.values()),swiss=len(swiss_hits),thin=len(thin)),indent=2))
    (folder/'DONE').write_text('DONE\n')

def main(argv):
    p=argparse.ArgumentParser()
    p.add_argument('--prefilter-flanks',action='store_true')
    for k in ('fl','gff3','gnm','target','id','db'):p.add_argument('-'+k,required=True)
    p.add_argument('--index-only',action='store_true')
    p.add_argument('--workdir',required=True)
    p.add_argument('--shared-cache-dir',default=None)
    p.add_argument('--shard',type=int,default=1);p.add_argument('--shards',type=int,default=1)
    p.add_argument('-pj',type=int,default=1)
    p.add_argument('-th',type=int,default=1);p.add_argument('-flank-n',type=int,default=3)
    p.add_argument('--contig-gap-n', type=int, default=10, help='Minimum consecutive Ns defining a contig boundary')
    p.add_argument('-txr',choices=(1,2,3),type=int,default=3)
    p.add_argument('-sst',default='diamond');add_sampling_options(p)
    args=p.parse_args(argv)
    if min(args.th,args.pj,args.flank_n,args.contig_gap_n)<1:p.error('Positive threads and flank count required')
    folder=Path(args.workdir).resolve();folder.mkdir(parents=True,exist_ok=True)
    if not 1<=args.shard<=args.shards:p.error('Invalid shard')
    if args.index_only:geometry(args,folder)
    else:run(args,folder)
    return 0
