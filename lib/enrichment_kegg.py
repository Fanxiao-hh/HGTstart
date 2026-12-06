"""Complete public KEGG gene-to-pathway mappings in a private workdir cache.

Only public Swiss-Prot cross-reference identifiers are sent, never sequences.
Offline mode leaves unqueried identifiers unresolved, never as zero pathways.
"""
import datetime,hashlib,json,os,re,time,urllib.request
from pathlib import Path
GENE=re.compile(r'[a-z][a-z0-9_]*:[A-Za-z0-9_.-]+')

def parse_links(text,requested):
    result={q:[] for q in requested}
    for line in text.splitlines():
        if not line:continue
        cols=line.split('\t')
        if len(cols)!=2 or cols[0] not in result:raise ValueError('Unexpected KEGG link response')
        match=re.fullmatch(r'path:[a-z][a-z0-9_]*?(\d{5})',cols[1])
        if not match:raise ValueError('Invalid KEGG pathway identifier')
        result[cols[0]].append('map'+match[1])
    return result

def complete(resources,manifest_sha,annotation,outdir):
    out=Path(outdir);out.mkdir(parents=True,exist_ok=True)
    data=json.loads(json.dumps(resources['kegg']));queries=sorted({m for r in annotation['records'] for m in re.findall(r'(?:^|;)\s*([a-z][a-z0-9_]*:[^\s;]+)',r['terms'].get('KEGGTerm',''))})
    if any(not GENE.fullmatch(q) for q in queries):raise ValueError('Invalid public KEGG gene cross-reference')
    cache=out/'kegg_cache.json';history=[]
    if cache.exists():
        old=json.loads(cache.read_text());payload=json.dumps(old['mapping'],sort_keys=True).encode()
        if hashlib.sha256(payload).hexdigest()!=old['mapping_sha256']:raise ValueError('KEGG cache checksum mismatch')
        if old['base_resource_sha256']==manifest_sha:
            data['genes'].update(old['mapping']['genes']);data['names'].update(old['mapping']['names'])
            history=old.get('requests',[])
    missing=[q for q in queries if q not in data['genes']];errors=[];requests=list(history)
    offline=os.environ.get('HGTSTART_ENRICHMENT_OFFLINE')=='1'
    if missing and not offline:
        for i in range(0,len(missing),10):
            group=missing[i:i+10];url='https://rest.kegg.jp/link/pathway/'+'+'.join(group)
            try:
                with urllib.request.urlopen(url,timeout=20) as response:
                    if response.status!=200:raise ValueError('KEGG HTTP status '+str(response.status))
                    raw=response.read();text=raw.decode('utf-8')
                resolved=parse_links(text,group);data['genes'].update(resolved)
                requests.append(dict(url=url,queried=group,response_sha256=hashlib.sha256(raw).hexdigest()))
            except Exception as exc:
                errors.append(dict(queried=group,error=str(exc)));break
            time.sleep(.5)
        unknown_paths=set(p for q in queries for p in data['genes'].get(q,[]))-data['names'].keys()
        if unknown_paths:
            try:
                with urllib.request.urlopen('https://rest.kegg.jp/list/pathway',timeout=20) as response:raw=response.read()
                names={}
                for line in raw.decode('utf-8').splitlines():
                    key,name=line.split('\t',1);key=key.removeprefix('path:')
                    if not re.fullmatch('map[0-9]{5}',key):raise ValueError('Invalid KEGG pathway catalog')
                    names[key]=name
                data['names'].update(names);requests.append(dict(url='https://rest.kegg.jp/list/pathway',response_sha256=hashlib.sha256(raw).hexdigest()))
            except Exception as exc:errors.append(dict(error=str(exc),pathways=sorted(unknown_paths)))
    mapping={'genes':data['genes'],'names':data['names']}
    record=dict(base_resource_sha256=manifest_sha,mapping=mapping,mapping_sha256=hashlib.sha256(json.dumps(mapping,sort_keys=True).encode()).hexdigest(),
        queried_cohort=queries,missing=[q for q in queries if q not in data['genes']],errors=errors,requests=requests,
        offline=offline,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),provider='KEGG REST API; academic use')
    tmp=out/'kegg_cache.json.tmp';tmp.write_text(json.dumps(record,indent=2)+'\n');os.replace(tmp,cache)
    resources['kegg']=data
    return record
