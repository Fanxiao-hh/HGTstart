"""Exploratory HGT-versus-CORE enrichment, using identical cohort annotation.

Physical coding loci are the units; overlapping cohorts are excluded. Missing
annotation is not a negative observation. Public KEGG cross-references can be
resolved into a private cache; offline/incomplete mappings never imply zero hits.
"""
import argparse, csv, hashlib, json, os, re, shutil, sys, math
from pathlib import Path
from collections import defaultdict, Counter
from functools import lru_cache

POLICY='hgt-core-locus-enrichment-v1'
NAMES={'GO_BP':'GO biological process','GO_MF':'GO molecular function',
       'GO_CC':'GO cellular component','KEGG':'KEGG pathways','eggNOG':'eggNOG functional categories'}
GO_NS={'biological_process':'GO_BP','molecular_function':'GO_MF','cellular_component':'GO_CC'}
GO_ROOTS={'GO:0008150','GO:0003674','GO:0005575'}
KEGG_OVERVIEW={'map01100','map01110','map01120'}

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()

def save(p,v):
    Path(p).write_text(json.dumps(v,indent=2,ensure_ascii=False,allow_nan=False)+'\n')

def read_tsv(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))

def tsv(p,rows,columns):
    with open(p,'w') as f:
        w=csv.DictWriter(f,fieldnames=columns,delimiter='\t',lineterminator='\n',extrasaction='ignore');w.writeheader();w.writerows(rows)

def bh(values):
    n=len(values);answer=[1.]*n;running=1.
    for rank,i in reversed(list(enumerate(sorted(range(n),key=lambda i:values[i]),1))):
        running=min(running,values[i]*n/rank);answer[i]=running
    return answer

def load_resources(root):
    root=Path(root);m=json.loads((root/'resources.json').read_text())
    for name,value in m['files'].items():
        if sha(root/name)!=value:raise ValueError('Changed enrichment resource: '+name)
    return {k:json.loads((root/f).read_text()) for k,f in [('go','go.json'),('egg','eggnog_categories.json'),('kegg','kegg_pathways.json')]},m

def term_mapper(resources):
    go=resources['go'];aliases={alt:key for key,t in go.items() for alt in t['alt']}
    @lru_cache(None)
    def resolve(key):
        key=aliases.get(key,key);t=go.get(key)
        if not t:return None
        if t.get('obsolete'):
            replacements=t.get('replacements',[])
            return resolve(replacements[0]) if len(replacements)==1 and replacements[0]!=key else None
        return key
    @lru_cache(None)
    def ancestors(key):
        t=go[key];result={key}
        for parent in t['parents']:
            parent=resolve(parent)
            if parent:result.update(ancestors(parent))
        return frozenset(result)
    labels={ns:{} for ns in NAMES}
    def convert(terms):
        result={ns:set() for ns in NAMES};missing=defaultdict(list)
        for raw in set(re.findall(r'GO:\d{7}',terms.get('GOTerm',''))):
            key=resolve(raw)
            if not key:missing['GO'].append(raw);continue
            for term in ancestors(key)-GO_ROOTS:
                ns=GO_NS.get(go[term]['namespace'])
                if ns:result[ns].add(term);labels[ns][term]=go[term]['name']
        for gene in set(re.findall(r'(?:^|;)\s*([a-z][a-z0-9_]*:[^\s;]+)',terms.get('KEGGTerm',''))):
            paths=resources['kegg']['genes'].get(gene)
            if paths is None:missing['KEGG'].append(gene);continue
            for term in set(paths)-KEGG_OVERVIEW:
                name=resources['kegg']['names'].get(term)
                if not name:missing['KEGG'].append(term);continue
                result['KEGG'].add(term);labels['KEGG'][term]=name
        for group in set(re.findall(r'\b(?:KOG\d+|COG\d+|ENOG\w+)\b',terms.get('EGGNOGTerm',''))):
            rec=resources['egg']['groups'].get(group)
            if rec is None:missing['eggNOG'].append(group);continue
            for category in rec['categories']:
                name=resources['egg']['categories'].get(category)
                if name:result['eggNOG'].add(category);labels['eggNOG'][category]=name
                else:missing['eggNOG'].append(group+':'+category)
        return result,dict(missing)
    return convert,labels

def analyze(workdir,resource_dir,annotation_report=None):
    from scipy.stats import fisher_exact
    workdir=Path(workdir);out=workdir/'Functional_enrichment';out.mkdir(exist_ok=True)
    report_path=Path(annotation_report) if annotation_report else out/'annotation/annotation_report.json'
    annotation=json.loads(report_path.read_text())
    if annotation.get('status')!='DONE':raise ValueError('Annotation has not completed')
    for kind in ('query','hits'):
        record=annotation[kind]
        if sha(record['path'])!=record['sha256']:raise ValueError('Changed annotation '+kind)
    records={r['query']:r for r in annotation['records']}
    if len(records)!=len(annotation['records']):raise ValueError('Duplicate annotation query')
    cohorts={c:set((workdir/(c+'ids.txt')).read_text().split()) for c in ('HGT','CORE')}
    if set(records)!=set.union(*cohorts.values()):raise ValueError('Annotation cohort mismatch')
    locusrows=read_tsv(workdir/'Compare/protein_loci.tsv');loci={}
    for r in locusrows:
        p=r['protein_id']
        if p in loci and loci[p]!=r['locus']:raise ValueError('Conflicting protein locus '+p)
        loci[p]=r['locus']
    if set(records)-loci.keys():raise ValueError('Missing physical-locus mapping; protein counts cannot substitute for loci')
    units={c:defaultdict(list) for c in cohorts}
    for c,ids in cohorts.items():
        for p in ids:units[c][loci[p]].append(p)
    shared=set(units['HGT'])&set(units['CORE'])
    for c in units:
        for locus in shared:del units[c][locus]
    resources,manifest=load_resources(resource_dir)
    from enrichment_kegg import complete as complete_kegg
    kegg_cache=complete_kegg(resources,sha(Path(resource_dir)/'resources.json'),annotation,out/'mapping_cache')
    convert,labels=term_mapper(resources)
    terms={c:{ns:{} for ns in NAMES} for c in cohorts};evidence=[];coverage=[];unresolved=[]
    for c,cohort in units.items():
        for locus,proteins in sorted(cohort.items()):
            combined={ns:set() for ns in NAMES};missing=defaultdict(set)
            for protein in sorted(proteins):
                rec=records[protein]
                if rec['status'] not in ('mapped_hit','no_hit','hit_accession_not_mapped'):raise ValueError('Failed or unknown search state')
                mapped,unmapped=convert(rec['terms'])
                for ns in NAMES:combined[ns].update(mapped[ns])
                for ns,ids in unmapped.items():missing[ns].update(ids)
                evidence.append(dict(cohort=c,locus=locus,protein=protein,search_status=rec['status'],
                    accession=(rec.get('hit') or {}).get('accession',''),sequence_sha256=rec['sequence_sha256'],
                    **{ns:';'.join(sorted(mapped[ns])) for ns in NAMES},
                    mapping_gaps=json.dumps(unmapped,sort_keys=True)))
            # Missing KEGG/eggNOG dictionary entries are unresolved mapping,
            # not term absence. Exclude such loci from that namespace's test.
            for ns in NAMES:
                gap=missing.get('GO' if ns.startswith('GO_') else ns)
                if gap:unresolved.append(dict(cohort=c,locus=locus,namespace=ns,ids=sorted(gap)))
                terms[c][ns][locus]=combined[ns] if not gap else set()
        for ns in NAMES:
            eligible=sum(bool(v) for v in terms[c][ns].values())
            coverage.append(dict(cohort=c,namespace=ns,total_loci=len(cohort),annotated_loci=eligible,
                                 unannotated_or_unresolved_loci=len(cohort)-eligible))
    tsv(out/'protein_annotations.tsv',evidence,['cohort','locus','protein','search_status','accession','sequence_sha256']+list(NAMES)+['mapping_gaps'])
    tsv(out/'annotation_coverage.tsv',coverage,['cohort','namespace','total_loci','annotated_loci','unannotated_or_unresolved_loci'])
    tests={};contributors=[];namespace_status={ns:'COMPLETE' for ns in NAMES}
    for ns in NAMES:
        if ns=='KEGG' and any(x['namespace']=='KEGG' for x in unresolved):
            # A cohort-specific incomplete dictionary can bias both numerator
            # and denominator. Suppress the entire test, not just those genes.
            tests[ns]=[];namespace_status[ns]='UNAVAILABLE_INCOMPLETE_PATHWAY_MAPPING'
            tsv(out/(ns+'.tests.tsv'),[],['namespace','term','name','p_value','q_value']);continue
        sets={c:{l:v for l,v in terms[c][ns].items() if v} for c in cohorts}
        universe=set().union(*(set().union(*v.values()) if v else set() for v in sets.values()))
        rows=[]
        for term in sorted(universe):
            carrying={c:[l for l,v in sets[c].items() if term in v] for c in cohorts}
            a,b=len(carrying['HGT']),len(carrying['CORE'])
            if a+b<2:continue
            nh,nc=len(sets['HGT']),len(sets['CORE'])
            if not nh or not nc:continue
            odds,p=fisher_exact([[a,nh-a],[b,nc-b]],alternative='greater')
            _,p_all=fisher_exact([[a,len(units['HGT'])-a],[b,len(units['CORE'])-b]],alternative='greater')
            fold=(a/nh)/(b/nc) if b else None
            row=dict(namespace=ns,term=term,name=labels[ns][term],hgt_count=a,core_count=b,hgt_total=nh,core_total=nc,
                     hgt_fraction=a/nh,core_fraction=b/nc,fold_enrichment=fold,odds_ratio=float(odds) if math.isfinite(odds) else None,
                     p_value=float(p),all_loci_p_value=float(p_all),hgt_all_loci=len(units['HGT']),core_all_loci=len(units['CORE']),
                     hgt_loci=';'.join(carrying['HGT']),core_loci=';'.join(carrying['CORE']))
            rows.append(row)
            for c in cohorts:
                for locus in carrying[c]:
                    contributors.append(dict(namespace=ns,term=term,cohort=c,locus=locus,proteins=';'.join(sorted(units[c][locus]))))
        q=bh([r['p_value'] for r in rows]);qa=bh([r['all_loci_p_value'] for r in rows])
        for r,x,y in zip(rows,q,qa):r.update(q_value=x,all_loci_q_value=y,significant=x<.05)
        tests[ns]=rows
        tsv(out/(ns+'.tests.tsv'),rows,list(rows[0]) if rows else ['namespace','term','name','p_value','q_value'])
    tsv(out/'term_genes.tsv',contributors,['namespace','term','cohort','locus','proteins'])
    result=dict(status='DONE',policy=POLICY,annotation_report_sha256=sha(report_path),resources=manifest,
                input_sha256={p:sha(workdir/p) for p in ['HGTids.txt','COREids.txt','Compare/protein_loci.tsv']},
                cohort_proteins={k:len(v) for k,v in cohorts.items()},cohort_loci={k:len(v) for k,v in units.items()},
                shared_loci_excluded=sorted(shared),coverage=coverage,unresolved_mappings=unresolved,
                tests=tests,namespace_status=namespace_status,kegg_mapping=dict(missing=kegg_cache['missing'],errors=kegg_cache['errors'],offline=kegg_cache['offline'],cache_sha256=sha(out/'mapping_cache/kegg_cache.json')),
                significant_terms={k:sum(r['significant'] for r in v) for k,v in tests.items()},
                methods=dict(unit='One physical coding locus; annotations unioned across its isoforms; shared HGT/CORE loci excluded.',
                test='One-sided Fisher exact test (HGT enrichment), BH across all tested terms in each namespace; combined term count >=2 before testing.',
                denominator='Loci with usable annotations in each namespace; no-hit, no-term and unresolved mapping excluded. All-locus sensitivity is also reported.',
                GO='is_a and part_of closure; obsolete terms resolve only with one replacement; three roots omitted.',
                KEGG='Exact Swiss-Prot KEGG gene to organism pathway links; pathways normalized to map IDs. Global maps 01100, 01110 and 01120 omitted.',
                eggNOG='Exact KOG/COG IDs to NCBI functional-category letters; unmapped ENOG identifiers excluded, not guessed.',
                limitation='Exploratory comparison with conserved BUSCO-derived CORE, not the whole genome. Homology-transferred annotations, unequal coverage and evolutionary dependence limit causal inference. HGT labels are candidates.'))
    save(out/'enrichment.json',result)
    save(out/'status.json',dict(status='DONE',policy=POLICY,result_sha256=sha(out/'enrichment.json')))
    return result

def prepare(args):
    workdir=Path(args.workdir);out=workdir/'Functional_enrichment';out.mkdir(exist_ok=True)
    root=Path(os.environ.get('HGTSTART_ENRICHMENT_DIR',str(Path(args.db)/'routinedatabase/functional_enrichment')))
    sp=Path(os.environ.get('HGTSTART_UNIPROT_DIR',str(Path(args.db)/'routinedatabase/uniprot')))
    missing=[str(p) for p in [root/'resources.json',sp/'uniprot_sprot.dmnd',sp/'sp_annotation.tsv.gz'] if not p.is_file()]
    if missing:
        save(out/'status.json',dict(status='UNAVAILABLE',missing=missing,reason='Required verified annotation resources are missing; no enrichment was computed.'))
        print('[functional_enrichment] unavailable: '+', '.join(missing));return
    load_resources(root)
    from search_cases import read_queries
    from swissprot_annotation import annotate_sequences
    sequences={h.split()[0]:s for h,s in read_queries(args.fl)}
    ids=set((workdir/'HGTids.txt').read_text().split())|set((workdir/'COREids.txt').read_text().split())
    if ids-sequences.keys():raise ValueError('Missing cohort protein sequence')
    base=Path(__file__).resolve().parents[1]
    platform='mac' if sys.platform=='darwin' else 'linux'
    options=[base/'vendor'/platform/'diamond',base/'vendor/diamond']
    from vendor_tools import find_tool
    diamond=find_tool('diamond',root=base)
    if not diamond:raise FileNotFoundError('DIAMOND is required for matched-cohort annotation')
    threads=max(1,args.th*args.pj)
    annotate_sequences({p:sequences[p] for p in ids},sp,out/'annotation',diamond,threads)
    result=analyze(workdir,root);save(out/'status.json',dict(status='DONE',policy=POLICY,result_sha256=sha(out/'enrichment.json')))
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--workdir',required=True);ap.add_argument('--resources',required=True)
    a=ap.parse_args();result=analyze(a.workdir,a.resources);print(json.dumps({'loci':result['cohort_loci'],'significant_terms':result['significant_terms']}))
