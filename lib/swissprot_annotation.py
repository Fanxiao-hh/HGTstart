"""Swiss-Prot top-hit annotation, distinct from query HOG/direct Pfam evidence.

Eight-column maps provide AC plus seven terms; an explicit ninth column may
provide KO. UniRef FASTA alone cannot provide an accession-to-function mapping.
Search failure raises; successful zero hits and unmapped hits remain distinct.
"""
import gzip,hashlib,json,os,subprocess,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import search_cases as sc

TERMS=['GOTerm','InterproscanTerm','PANTHERTerm','PfamTerm','SuperFamilyTerm','KEGGTerm','EGGNOGTerm','KO']
MISSING={'','-','NA','N/A','None'}
def normalize(value):return 'NA' if value in MISSING else value

def load_map(path):
    mapping={};width=None
    with gzip.open(path,'rt',encoding='utf-8') as stream:
        for number,line in enumerate(stream,1):
            cols=line.rstrip('\r\n').split('\t')
            if len(cols) not in (8,9) or not cols[0]:raise ValueError('Invalid annotation mapping row %d'%number)
            if width is None:width=len(cols)
            if len(cols)!=width:raise ValueError('Mixed mapping schemas')
            values=[normalize(v) for v in cols[1:]]
            if len(values)==7:values.append('NA')
            if cols[0] in mapping and mapping[cols[0]]!=values:raise ValueError('Conflicting accession '+cols[0])
            mapping[cols[0]]=values
    if not mapping:raise ValueError('Empty Swiss-Prot mapping')
    return mapping,width

def accession(subject):
    fields=subject.split('|')
    if len(fields)>1:
        if len(fields)<3 or fields[0] not in ('sp','tr') or not fields[1]:raise ValueError('Unsupported subject identity: '+subject)
        return fields[1]
    return subject

def parse_hits(path,known):
    hits={}
    with open(path) as stream:
        for line in stream:
            if not line.strip():continue
            row=line.rstrip('\n').split('\t')
            if len(row)!=8 or row[0] not in known:raise ValueError('Invalid Swiss-Prot search output')
            # A single best target can contain several HSPs. Keep its best HSP.
            key=(float(row[2]),-float(row[3]))
            hit=dict(accession=accession(row[1]),subject=row[1],evalue=float(row[2]),bitscore=float(row[3]),identity_pct=float(row[4]),alignment_length=int(row[5]),query_length=int(row[6]),subject_length=int(row[7]))
            if row[0] not in hits or key<hits[row[0]][0]:hits[row[0]]=(key,hit)
    return {q:x[1] for q,x in hits.items()}

def annotate_sequences(sequences,uniprot_dir,outdir,diamond,threads):
    if threads<1:raise ValueError('threads must be positive')
    if any(not seq for seq in sequences.values()):raise ValueError('Missing query sequence; do not report as no hit')
    root=Path(uniprot_dir);out=Path(outdir);out.mkdir(parents=True,exist_ok=True)
    db=root/'uniprot_sprot.dmnd';mapping_file=root/'sp_annotation.tsv.gz'
    mapping,width=load_map(mapping_file)
    config=dict(database=sc.file_record(db),mapping=sc.file_record(mapping_file),schema_columns=width)
    names=sorted(sequences);ids={'q%06d'%i:name for i,name in enumerate(names)}
    query=out/'queries.faa';query.write_text(''.join('>%s\n%s\n'%(q,sequences[name]) for q,name in ids.items()))
    hitsfile=out/'hits.tsv'
    command=[str(diamond),'blastp','--db',str(db),'--query','{query}','--out','{output}','--outfmt','6','qseqid','sseqid','evalue','bitscore','pident','length','qlen','slen','--max-target-seqs','1','--evalue','1e-5','--threads',str(threads)]
    if not sc.run(query,hitsfile,command,[db,mapping_file],threads,'swissprot'):
        cmd=[str(query) if t=='{query}' else str(hitsfile) if t=='{output}' else t for t in command]
        with (out/'diamond.log').open('w') as log:subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
    hits=parse_hits(hitsfile,ids);values={};evidence=[]
    for q,name in ids.items():
        hit=hits.get(q);ann=mapping.get(hit['accession']) if hit else None
        status='mapped_hit' if ann is not None else 'hit_accession_not_mapped' if hit else 'no_hit'
        go,ipr,pan,pfam,sup,kegg,egg,ko=ann if ann is not None else ['NA']*8
        values[name]=['NA',egg,pan,sup,ipr,go,kegg,pfam,ko]
        evidence.append(dict(query=name,search_id=q,sequence_sha256=hashlib.sha256(sequences[name].encode()).hexdigest(),status=status,hit=hit,terms=dict(zip(TERMS,ann or ['NA']*8))))
    if sc.file_record(db)!=config['database'] or sc.file_record(mapping_file)!=config['mapping']:raise ValueError('Annotation database changed')
    report=dict(status='DONE',source='UniProtKB/Swiss-Prot top1 homology transfer, not independent query domain validation',database=config,command_template=command,threads=threads,query=sc.file_record(query),hits=sc.file_record(hitsfile),records=evidence,KO_source='absent_in_8_column_map' if width==8 else 'explicit_mapping_column_9',UniRef90_status='not_configured_with_validated_index_and_annotation_map')
    (out/'annotation_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    return values,report
