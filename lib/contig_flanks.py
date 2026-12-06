"""Contig boundaries for physical flanks. Coordinates remain in the original assembly."""
import hashlib
import json
import re
from bisect import bisect_left
from pathlib import Path

MARKER = '##hgtstart-flank-contigs-v1 '
def genome_intervals(path, gap_n=10):
    """One-based inclusive coordinates and sequence length; handle wrapped/lowercase N runs."""
    if gap_n < 1:
        raise ValueError("Contig gap length must be positive")
    gaps = re.compile(rb"[Nn]{%d,}" % gap_n)
    result = {}
    key = None
    parts = []
    def finish():
        seq = b''.join(parts)
        result[key] = [len(seq), [[m.start()+1, m.end()] for m in gaps.finditer(seq)]]
    with open(path, 'rb') as stream:
        for line in stream:
            if line.startswith(b'>'):
                if key is not None: finish()
                key = line[1:].split()[0].decode()
                if key in result: raise ValueError('Duplicate genomic sequence ID: '+key)
                parts = []
            elif line.strip():
                if key is None: raise ValueError('Sequence before FASTA header')
                parts.append(b''.join(line.split()))
    if key is not None: finish()
    if not result: raise ValueError('Empty genome FASTA')
    return result

def annotate(source, genome, folder, gap_n=10):
    import shutil
    folder=Path(folder)
    index=folder/'contigs.json'
    records = genome_intervals(genome, gap_n)
    with open(source) as src:
        for line in src:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t')
            if len(fields) == 9 and fields[2].lower() == 'region':
                attrs = {value.lower() for value in fields[8].split(';')}
                if 'is_circular=true' in attrs:
                    record = records[fields[0]]
                    if len(record) == 2:
                        record.append(True)
    blob=json.dumps(records,separators=(',',':')).encode()
    tmp=index.with_suffix('.tmp')
    tmp.write_bytes(blob);tmp.replace(index)
    annotation=folder/'context.gff3'
    tmp=annotation.with_suffix('.tmp')
    with tmp.open('wb') as out, open(source,'rb') as src:
        out.write((MARKER+index.name+' '+hashlib.sha256(blob).hexdigest()+'\n').encode())
        shutil.copyfileobj(src,out,1024*1024)
    tmp.replace(annotation)
    return annotation

def context_marker(path):
    path = Path(path)
    with path.open() as stream:
        line = stream.readline()
    if not line.startswith(MARKER) and path.name == 'context.gff3.2':
        original = path.with_name('context.gff3')
        if original.is_file() and (path.parent/'configuration.json').is_file():
            with original.open() as stream:
                line = stream.readline()
    return line if line.startswith(MARKER) else None

def read_index(path):
    line=context_marker(path)
    if line is None:return None
    filename,sha=line[len(MARKER):].strip().split()
    blob=(Path(path).parent/filename).read_bytes()
    if hashlib.sha256(blob).hexdigest()!=sha:raise ValueError('Changed contig coordinates: '+str(path))
    return json.loads(blob)

def partition(coords,record):
    length,gaps=record[:2]
    if len(record)>2 and record[2]:
        # Rotate a gapped circle immediately after a real assembly gap.
        # On a closed circle, keep the FASTA origin only as an ordering key.
        origin = gaps[0][1] if gaps else 0
        shifted = sorted((((a-origin-1)%length+1,(b-origin-1)%length+1) for a,b in gaps))
        ends = [b for a,b in shifted]
        groups = {}
        blocked = []
        for pos,(lo,hi,strand) in coords.items():
            if lo < 1:
                raise ValueError('Invalid circular annotation start')
            a=(lo-origin-1)%length+1
            b=a+hi-lo
            seg=bisect_left(ends,a)
            if gaps and (b>length or (seg<len(shifted) and shifted[seg][0]<=b)):
                blocked.append(pos)
            else:
                groups.setdefault(seg,[]).append((a,pos))
        return [tuple(p for a,p in sorted(group)) for group in groups.values()]+[(p,) for p in blocked],blocked
    ends=[end for start,end in gaps]
    segments={}
    blocked=[]
    for pos,(lo,hi,strand) in coords.items():
        seg=bisect_left(ends,lo)
        if lo<1 or hi>length:raise ValueError('Annotation outside genomic sequence')
        if seg<len(gaps) and gaps[seg][0]<=hi:
            blocked.append(pos)
        else:segments.setdefault(seg,[]).append(pos)
    return [tuple(v) for v in segments.values()]+[(p,) for p in blocked],blocked

def attach(data,paths):
    indexes=[read_index(p) for p in paths]
    if not any(i is not None for i in indexes):return data
    order={}; by_pos={};blocked=set();offsets={};rings=set()
    for chrom,coords in data['position_coordinates'].items():
        original=data['chrom_labels'][chrom]
        index=indexes[data['chrom_sources'][chrom]['index']-1]
        if index is None:groups=[tuple(sorted(coords))];spans=[]
        else:
            if original not in index:raise ValueError('Annotation scaffold missing in genome: '+original)
            rec=index[original]
            groups,spans=partition(coords,rec)
            if len(rec)>2 and rec[2]:
                offsets[chrom]={pos:i for group in groups for i,pos in enumerate(group)}
                if not rec[1]:rings.add(chrom)
        order[chrom]=groups
        by_pos[chrom]={pos:g for g in groups for pos in g}
        blocked.update((chrom,p) for p in spans)
    data.update(contig_groups=order,contig_by_pos=by_pos,contig_gap_loci=blocked,contig_offsets=offsets,contig_rings=rings)
    return data

def offset(locations, chrom, order, pos):
    mapped=locations.get('contig_offsets',{}).get(chrom)
    return mapped[pos] if mapped is not None else bisect_left(order,pos)

def outward(order, start, direction, count, circular):
    for step in range(1,count+1):
        idx=start+direction*step
        if circular:idx%=len(order)
        elif not 0<=idx<len(order):break
        yield order[idx]

def prior_calls(args):
    """Read search receipts only for contig annotations explicitly selected as inputs."""
    import os
    import sqlite3
    import flanking_cases as fc
    calls={}
    engines={}
    gff=getattr(args,'gff3',None)
    if not gff:return calls
    for annotation in gff.split(','):
        source=Path(annotation)
        if not source.is_file():continue
        if not context_marker(source):continue
        folder=source.parent
        config=json.loads((folder/'configuration.json').read_text())
        from flank_votes import POLICY
        if config.get('vote_policy') != POLICY:
            continue
        fasta,size,mtime=config['inputs'][0]
        st=Path(fasta).stat()
        if [st.st_size,st.st_mtime_ns]!=[size,mtime] or config['database']!=fc.database_stamp(args.db) or config['rank']!=args.taxonresolution or config['sampling']!=fc.sampling(args):
            raise ValueError('Flank evidence configuration mismatch: '+str(folder))
        for i in range(1,config['shards']+1):
            part=folder/('part%04d'%i)
            if not (part/'DONE').is_file():raise ValueError('Incomplete flank screen: '+str(part))
            conn=sqlite3.connect((part/'evidence.sqlite3').resolve().as_uri()+'?mode=ro',uri=True)
            try:
                has_engine=conn.execute("select 1 from sqlite_master where type='table' and name='hit_engine'").fetchone()
                query=("select h.source,h.protein,h.data,e.engine from hits h left join hit_engine e using(source,protein)"
                       if has_engine else "select source,protein,data,NULL from hits")
                for kind,p,raw,engine in conn.execute(query):
                    entry=calls.setdefault((fasta,config['host'],p),{})
                    key=(fasta,config['host'],p,kind)
                    engine=engine or ('diamond' if kind=='swiss' else config['sst'])
                    value=json.loads(raw)
                    if kind in entry and entry[kind]!=value:
                        if engines[key]==engine:raise ValueError('Conflicting cached hits for '+p)
                        if engine!='mmseqs':continue
                    if key not in engines or engine=='mmseqs' or engines[key]!='mmseqs':
                        entry[kind]=value
                        engines[key]=engine
            finally:conn.close()
    return calls
