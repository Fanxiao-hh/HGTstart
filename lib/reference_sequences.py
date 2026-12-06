"""Identity-checked outside-homolog sequence recovery, one independent case per bucket.

Uses current tree alignments or current EX protein hashes, then an exact row-ID
protein/CDS join. A matching label alone never certifies a CDS. The caller owns
its allocation; local case processes share that thread budget and never submit
scheduler jobs. --case/--case-id also permit explicit scheduled case workers.
"""
import argparse,csv,gzip,hashlib,itertools,json,os,re,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from lib.reference_comparison import canonical_name,representatives


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def digest(v):return hashlib.sha256(json.dumps(v,sort_keys=True).encode()).hexdigest()
def fasta(path):
    out={};key=None
    if not path.is_file():return out
    for l in path.read_text().splitlines():
        if l.startswith('>'):key=l[1:].split()[0];out[key]=''
        elif key:out[key]+=re.sub('[^A-Za-z*]','',l).upper()
    return out

def translation_tables(protein,cds):
    from Bio.Seq import Seq
    from Bio.Data import CodonTable
    if not cds or len(cds)%3 or set(cds)-set('ACGTN'):return []
    p=protein.rstrip('*');out=[]
    for code in (1,11,4,6,12,25):
        a=str(Seq(cds).translate(table=code)).rstrip('*')
        if a==p or (len(a)==len(p) and p.startswith('M') and a[1:]==p[1:]
                    and cds[:3] in CodonTable.unambiguous_dna_by_id[code].start_codons):out.append(code)
    return out

def identity(name):
    return canonical_name(name).replace('NA--Discosea--','Amoebozoa--Discosea--')
def subsequence(a,b):
    it=iter(b.rstrip('*'));return all(c in it for c in a.rstrip('*'))
def chunks(p):
    with gzip.open(p,'rt') as f:
        while True:
            a=list(itertools.islice(f,3000))
            if not a:break
            yield a

def prepare(info,dbpath,workdir,threads=4,cases=0,case_id=0):
    """Read retained main triplets, or manifest-verified EX protein without CDS."""
    from lib.subdb_sequences import lookup, POLICY
    info=Path(info);db=Path(dbpath);workdir=Path(workdir);names=representatives(info)
    if int(threads)<1:raise ValueError('Reference reader requires >=1 allocated CPU')
    if case_id:names={q:n for i,(q,n) in enumerate(names.items()) if i%max(cases,1)+1==case_id}
    known=lookup(db,names.values())
    unresolved=[n for n in names.values() if n not in known]
    if unresolved:
        from lib.ex_reference_protein import lookup as ex_lookup
        known.update(ex_lookup(db,unresolved))
        unresolved=[n for n in unresolved if n not in known]
    if unresolved:raise ValueError('Selected MMSH missing from authoritative subdb or verified EX representatives: '+repr(unresolved))
    for q,n in names.items():
        if n not in known:continue
        alignment=fasta(workdir/'alignmentdir'/(q+'.fas')).get(n,'')
        if alignment and not subsequence(alignment,known[n]['protein']):
            raise ValueError('Primary subdb protein differs from current tree alignment: '+n)
    statuses={q:dict(name=n,status=known[n]['cds_status'],authority=known[n]['authority'],protein_available=True,cds_available=bool(known[n]['cds'])) for q,n in names.items()}
    out=workdir/'reference_sequences';out.mkdir(parents=True,exist_ok=True)
    if case_id:return known
    # Workdir evidence is scoped to requested records, not a replacement database.
    records=out/'verified_records.json';records.write_text(json.dumps(known,indent=2)+'\n')
    manifest=db/'ex_dataset_manifest.json'
    registry=dict(authority=POLICY,records=str(records.resolve()),records_sha256=sha(records),database_manifest_sha256=sha(manifest) if manifest.is_file() else None)
    rp=out/'registry.json';rp.write_text(json.dumps(registry,indent=2)+'\n')
    (out/'status.json').write_text(json.dumps(statuses,indent=2)+'\n')
    os.environ['HGTSTART_REFERENCE_REGISTRY']=str(rp.resolve())
    return known

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--info',required=True);p.add_argument('--db',required=True);p.add_argument('--workdir',required=True);p.add_argument('--threads',type=int,default=4);p.add_argument('--case',type=int,default=0);p.add_argument('--case-id',type=int,default=0)
    a=p.parse_args();prepare(a.info,a.db,a.workdir,a.threads,a.case,a.case_id)
