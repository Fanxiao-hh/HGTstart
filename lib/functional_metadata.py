"""Add traceable descriptions and KO assignments without inventing HOG functions.

No network calls or searches occur in a pipeline run. Exact-query records in the
database metadata registry must match the query protein SHA. Primary-database
descriptions also require exact accession, taxonomy ID and protein sequence.
"""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile

NA = {'', '.', '-', 'NA', 'N/A', 'None'}
COLUMNS = ['Description', 'DescriptionSource', 'DescriptionEvidence',
           'KO', 'KOSource', 'KOStatus', 'KOEvidence']

def sequence_sha(seq):
    return hashlib.sha256(''.join(seq.split()).upper().rstrip('*').encode()).hexdigest()

def read_fasta(path, wanted):
    found={}; current=None
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith('>'):
                key=line[1:].split()[0];current=key if key in wanted else None
                if current:found[current]=''
            elif current:found[current]+=line.strip()
    return found

def _candidate_shortnames(shortname, stem_prefix=''):
    out = [shortname]
    if stem_prefix and shortname.startswith(stem_prefix) and len(shortname) > len(stem_prefix):
        out.append(shortname[len(stem_prefix):])
    stripped_s = re.sub(r'^s\d+__', '', shortname)
    if stripped_s != shortname:
        out.append(stripped_s)
    stripped_code = re.sub(r'^[A-Za-z]+\d+_', '', stripped_s)
    if stripped_code != stripped_s and stripped_code:
        out.append(stripped_code)
    return list(dict.fromkeys(x for x in out if x))

def query_sequences(workdir, rows):
    workdir=Path(workdir);qid=workdir/'Query_sequences_id.txt'
    if not qid.is_file():return {}
    wanted={r.get('#GeneName',r.get('GeneName')) for r in rows};out={};sources={}
    for line in qid.read_text().splitlines():
        c=line.split('\t')
        if len(c)<4 or c[1] not in wanted:continue
        for sub in ('filesdir', '_run'):
            private=workdir/sub/c[0]
            if private.is_file():
                seq=read_fasta(private,{c[0],c[1],c[2]})
                if len(seq)==1:
                    out[c[1]]=next(iter(seq.values()))
                    break
        if c[1] in out:continue
        for path in (Path(c[3]),workdir/c[3],workdir.parent/c[3]):
            if path.is_file():sources.setdefault(path,{})[c[2]]=c[1];break
    for path, aliases in sources.items():
        for short,seq in read_fasta(path,set(aliases)).items():out[aliases[short]]=seq
    return out

def registry(db):
    path=Path(db)/'functional_metadata_registry.json'
    if not path.is_file():return {},None
    config=json.loads(path.read_text())
    if config.get('schema')!=1:raise ValueError('Unsupported functional metadata registry')
    records=Path(db)/config['records'];raw=records.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=config['records_sha256']:
        raise ValueError('Functional metadata records SHA mismatch')
    if config.get('dataset_manifest_sha256'):
        actual=hashlib.sha256((Path(db)/'ex_dataset_manifest.json').read_bytes()).hexdigest()
        if actual!=config['dataset_manifest_sha256']:raise ValueError('Functional metadata database identity mismatch')
    return json.loads(raw)['queries'],str(path)

def main_description(db, row, seq, buckets, stem_prefix=''):
    if not seq:return None
    hog=row.get('OGFamily',row.get('HOG','NA'))
    if not hog.startswith('HOG:'):return None
    name=row.get('#GeneName',row.get('GeneName',''));bits=name.split('--',2)
    if len(bits)!=3 or '@@' not in name:return None
    tax_suffix='@@'+name.rsplit('@@',1)[1]
    suffixes=tuple('.'+sn+tax_suffix for sn in _candidate_shortnames(row.get('Shortname',''), stem_prefix))
    if not suffixes:return None
    keys=list(dict.fromkeys([hog,hog.rsplit('.',1)[0],hog.split('.')[0]]));matches=[]
    for bucket in buckets:
        b=bucket.name.split('--',1)
        if len(b)!=2 or b[1]!=bits[1] or (bits[1]=='NA' and b[0].split('.')[-1]!=bits[0].split('.')[-1]):continue
        for key in keys:
            annot=bucket/'hog'/(key+'.annot');fasta=bucket/'hog'/(key+'.fasta')
            if not annot.is_file() or not fasta.is_file():continue
            raw=annot.read_bytes();records=[]
            for line in raw.decode().splitlines():
                c=line.split('\t')
                if len(c)>=4 and any(c[1].endswith(sfx) for sfx in suffixes) and c[2] not in NA:records.append(c)
            if not records:continue
            proteins=read_fasta(fasta,{c[0] for c in records})
            for c in records:
                if c[0] in proteins and sequence_sha(proteins[c[0]])==sequence_sha(seq):
                    matches.append(dict(Description=c[2],DescriptionSource='main_database_exact_protein',
                         DescriptionEvidence=str(annot)+'#'+c[0],annotation_sha256=hashlib.sha256(raw).hexdigest()))
    if len({r['Description'] for r in matches})==1:return matches[0]
    return None

def _stem_prefixes_by_gene(workdir):
    qid=Path(workdir)/'Query_sequences_id.txt'
    if not qid.is_file():return {}
    out={}
    for line in qid.read_text().splitlines():
        c=line.split('\t')
        if len(c)>=4 and c[3] not in NA:
            stem=Path(c[3]).stem
            if '_' in stem:
                out[c[1]]=stem.split('_',1)[0]+'_'
    return out

def enrich_table(db, workdir, table, threads=1, sequences=None, evidence_destination=None):
    try:
        from .ko_resolver import resolve_ko_from_annotations
    except ImportError:
        from ko_resolver import resolve_ko_from_annotations
    table=Path(table)
    with table.open() as stream:
        reader=csv.DictReader(stream,delimiter='\t');fields=reader.fieldnames;rows=list(reader)
    if not fields:raise ValueError('Missing final table header')
    known,reg=registry(db);sequences=query_sequences(workdir,rows) if sequences is None else sequences
    stem_prefixes=_stem_prefixes_by_gene(workdir)
    subdb=Path(db)/'subdb';buckets=list(subdb.iterdir()) if subdb.is_dir() else []
    def annotate(row):
        name=row.get('#GeneName',row.get('GeneName',''));seq=sequences.get(name,'');cached=known.get(name)
        verified=bool(seq and cached and cached.get('protein_sha256')==sequence_sha(seq))
        values={k:'NA' for k in COLUMNS};values['KOStatus']='no_verified_mapping'
        main=main_description(db,row,seq,buckets,stem_prefix=stem_prefixes.get(name,''))
        if verified:
            values.update({k:cached.get(k,'NA') for k in COLUMNS})
        if main:values.update({k:main[k] for k in ['Description','DescriptionSource','DescriptionEvidence']})
        if values['Description'] in NA and row.get('Description','NA') not in NA:
            for k in ['Description','DescriptionSource','DescriptionEvidence']:values[k]=row.get(k,'NA')
        if row.get('KO','NA') not in NA:
            if values['KO'] not in NA and row['KO']!=values['KO']:raise ValueError('Conflicting existing and registered KO for '+name)
            if values['KO'] in NA:
                for k in ['KO','KOSource','KOStatus','KOEvidence']:values[k]=row.get(k,'existing_annotation')
        if values['KO'] in NA:
            ko_val,ko_src,ko_st,ko_ev=resolve_ko_from_annotations(
                kegg_term=row.get('KEGGTerm','NA'),
                go_term=row.get('GOTerm','NA'),
                description=values.get('Description','NA'),
                existing_ko='NA',
            )
            if ko_val not in NA:
                values.update(KO=ko_val,KOSource=ko_src,KOStatus=ko_st,KOEvidence=ko_ev)
        if values['KO'] not in NA and not all(re.fullmatch(r'K\d{5}',k) for k in values['KO'].split(';')):
            raise ValueError('Invalid KO identifier for '+name)
        evidence={'gene':name,'query_sequence_sha256':sequence_sha(seq) if seq else None,
                  'registry':reg,'registry_sequence_verified':verified,'main_database':main,'annotation':values}
        return dict(row,**values),evidence
    with ThreadPoolExecutor(max_workers=max(1,int(threads))) as pool:result=list(pool.map(annotate,rows))
    enriched=[x[0] for x in result];evidence=[x[1] for x in result]
    # Description is adjacent to OGFamily; other provenance columns remain at the end.
    header=[k for k in fields if k!='Description']
    at=header.index('OGFamily')+1 if 'OGFamily' in header else len(header)
    header.insert(at,'Description');header += [k for k in COLUMNS if k not in header]
    ep=Path(evidence_destination or table.parent/'functional_annotation'/'metadata_evidence.json');ep.parent.mkdir(parents=True,exist_ok=True)
    payload={'schema':1,'rows':evidence,'semantics':'Exact-protein descriptions; KO sources distinguish direct mapping from homology transfer. No HOG-wide function inference.'}
    ep.write_text(json.dumps(payload,indent=2)+'\n')
    fd,tmp=tempfile.mkstemp(prefix='.metadata-table.',dir=table.parent)
    try:
        with os.fdopen(fd,'w') as stream:
            w=csv.DictWriter(stream,fieldnames=header,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(enriched)
        os.replace(tmp,table)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)
    return {'rows':len(rows),'descriptions':sum(r['Description'] not in NA for r in enriched),
            'KO':sum(r['KO'] not in NA for r in enriched),'evidence':str(ep),'searches_run':0}
