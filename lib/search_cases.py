"""Independent FASTA search cases with checksum-gated merge and zero-hit reuse.

HGTSTART_SEARCH_CASES uses the same explicit resource limits as flank cases.
Each task gets its own input/output and receipt; only the parent writes the
merged table. No change to the tool's scoring or hit filtering is made here.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import uuid

from vendor_tools import find_tool, require_tool_path
import case_pipeline as cp
import flanking_cases as fc

ROOT=Path(__file__).resolve().parents[1]

def read_queries(path):
    entries=[];header=None;lines=[];seen=set()
    with open(path) as stream:
        for line in stream:
            if line.startswith('>'):
                if header is not None:entries.append((header,''.join(lines)))
                header=line[1:].strip();key=header.split()[0]
                if key in seen:raise ValueError('Duplicate query identity: '+key)
                seen.add(key);lines=[]
            elif line.strip():
                if header is None:raise ValueError('Sequence before FASTA header')
                lines.append(''.join(line.split()))
    if header is not None:entries.append((header,''.join(lines)))
    return entries

def partition(entries,count):
    groups=[[] for _ in range(min(count,len(entries)))];sizes=[0]*len(groups)
    for entry in sorted(entries,key=lambda e:(-len(e[1]),e[0])):
        i=min(range(len(groups)),key=lambda k:(sizes[k],k));groups[i].append(entry);sizes[i]+=len(entry[1])
    return groups

def file_record(path):
    path=Path(path).resolve();s=path.stat()
    return dict(path=str(path),bytes=s.st_size,mtime_ns=s.st_mtime_ns,sha256=fc.sha(path))

def manifest_for(query,command,databases,threads,cases):
    entries=read_queries(query)
    if command.count('{query}')!=1 or command.count('{output}')!=1:
        raise ValueError('Exactly one query and output placeholder required')
    executable=find_tool(command[0], root=ROOT)
    tool=file_record(executable)
    with ThreadPoolExecutor(max_workers=threads) as pool:dbs=list(pool.map(file_record,databases))
    return dict(version=1,query_sha256=fc.sha(query),tool=tool,databases=dbs,
                command=[tool['path']]+list(command[1:]),threads=threads,
                groups=[[list(e) for e in group] for group in partition(entries,cases)],runner_sha256=fc.sha(__file__))

def verify_case(mpath,cid):
    result=cp.load(mpath.parent/('case%d.result.json'%cid))
    if result['status']!='DONE' or result['manifest_sha256']!=fc.sha(mpath) or result['case_id']!=cid:
        raise ValueError('Unverified search case completion')
    path=Path(result['output']['path'])
    if path.stat().st_size!=result['output']['bytes'] or fc.sha(path)!=result['output']['sha256']:
        raise ValueError('Changed search case output')
    return result

def blast_database(fasta,executable,outdir):
    """Build one private nucleotide index, reuse only checksum-verified outputs."""
    try:
        import blast_safe as _bs
    except ImportError:
        _bs=None
    executable=find_tool(executable, root=ROOT)
    identity=dict(sequence_sha256=fc.sha(fasta),tool_sha256=fc.sha(executable),dbtype='nucl')
    folder=Path(outdir)/'.search_cases/blastdb'/cp.fingerprint(identity)[:24];folder.mkdir(parents=True,exist_ok=True)
    prefix=folder/'db';receipt=folder/'ready.json'
    with (folder/'build.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if receipt.exists():
            record=cp.load(receipt)
            if record['identity']!=identity:raise ValueError('BLAST index identity mismatch')
            for item in record['outputs']:
                if file_record(item['path'])!=item:raise ValueError('Changed BLAST index')
        else:
            if (folder/'started.json').exists():raise ValueError('Incomplete BLAST index; preserve and inspect before retry')
            command=(_bs.prepare_makeblastdb(executable,Path(fasta).resolve(),prefix,'nucl')
                     if _bs else [str(executable),'-in',str(Path(fasta).resolve()),'-dbtype','nucl','-out',str(prefix)])
            cp.save(folder/'started.json',dict(identity=identity,command=command))
            subprocess.run(command,check=True,stdout=subprocess.DEVNULL)
            files=sorted(folder.glob('db.*'))
            if not files:raise ValueError('makeblastdb produced no index')
            cp.save(receipt,dict(identity=identity,outputs=[file_record(p) for p in files]))
    out_prefix=Path(_bs.blast_db_prefix(prefix)) if _bs else prefix
    return out_prefix,[Path(x['path']) for x in cp.load(receipt)['outputs']]

def worker(mpath,cid):
    mpath=Path(mpath);m=cp.load(mpath)
    require_tool_path(m['tool']['path'], root=ROOT)
    if m['runner_sha256']!=fc.sha(__file__) or fc.sha(m['tool']['path'])!=m['tool']['sha256']:
        raise ValueError('Search implementation changed')
    # Parent verified database content before deriving this manifest. Workers
    # reject file changes; the parent repeats full SHA verification before merge.
    for d in m['databases']:
        s=Path(d['path']).stat()
        if (s.st_size,s.st_mtime_ns)!=(d['bytes'],d['mtime_ns']):raise ValueError('Database changed')
    if not 1<=cid<=len(m['groups']):raise ValueError('Invalid case ID')
    attempt=mpath.parent/('case%d'%cid)/uuid.uuid4().hex;attempt.mkdir(parents=True)
    query=attempt/'query.fasta';output=attempt/'hits.tsv'
    query.write_text(''.join('>%s\n%s\n'%(e[0],e[1]) for e in m['groups'][cid-1]))
    cmd=[str(query) if x=='{query}' else str(output) if x=='{output}' else x for x in m['command']]
    result=dict(case_id=cid,manifest_sha256=fc.sha(mpath),command=cmd,query_sha256=fc.sha(query),
                threads=m['threads'],status='FAILED',host=os.uname().nodename,pid=os.getpid(),started=cp.now())
    try:
        samples=[]
        with (attempt/'tool.log').open('w') as log:
            process=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT)
            while process.poll() is None:
                try:
                    status=Path('/proc/%d/status'%process.pid).read_text()
                    fields=dict(line.split(':',1) for line in status.splitlines() if ':' in line)
                    sample=dict(elapsed_s=time.monotonic(),pid=process.pid,nlwp=int(fields['Threads']),command=Path('/proc/%d/cmdline'%process.pid).read_bytes().replace(b'\0',b' ').decode())
                    if not samples or sample['nlwp']!=samples[-1]['nlwp']:samples.append(sample)
                except (OSError,KeyError):
                    if sys.platform=='darwin' and (not samples or time.monotonic()-samples[-1]['elapsed_s']>.5):
                        ps=subprocess.run(['ps','-M','-p',str(process.pid),'-o','pid='],capture_output=True,text=True)
                        command=subprocess.run(['ps','-p',str(process.pid),'-o','command='],capture_output=True,text=True).stdout.strip()
                        if command:samples.append(dict(elapsed_s=time.monotonic(),pid=process.pid,nlwp=len(ps.stdout.splitlines()),command=command))
                time.sleep(0.01)
            result['actual_process_samples']=samples
            result['observed_max_nlwp']=max((x['nlwp'] for x in samples),default=None)
            if process.returncode:raise subprocess.CalledProcessError(process.returncode,cmd)
        if not output.is_file():raise ValueError('Successful search omitted output')
        result.update(status='DONE',output=file_record(output),log=file_record(attempt/'tool.log'))
    except BaseException as e:
        result['error']=str(e);raise
    finally:
        result['finished']=cp.now();cp.save(attempt/'result.json',result);cp.save(mpath.parent/('case%d.result.json'%cid),result)
    marker=mpath.parent/'.progress/step4'/('case%d'%cid);marker.parent.mkdir(parents=True,exist_ok=True);marker.write_text('DONE\n')

def run(query,output,command,databases,threads,kind):
    raw=os.environ.get('HGTSTART_SEARCH_CASES')
    config=fc.local_config(threads, raw, default_cases=None)
    if threads!=config['threads']:raise ValueError('Search threads differ from case resource allocation')
    cases=int(config.get('cases',config['jobs']))
    if cases<1:raise ValueError('cases must be positive')
    m=manifest_for(query,command,databases,threads,cases)
    parent=Path(output).parent/'.search_cases'/kind;parent.mkdir(parents=True,exist_ok=True)
    with (parent/'controller.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        batch=parent/cp.fingerprint(m)[:24];batch.mkdir(exist_ok=True);mpath=batch/'manifest.json'
        if mpath.exists():
            if cp.load(mpath)!=m:raise ValueError('Search manifest collision')
        else:cp.save(mpath,m)
        publication=batch/'published.json'
        records=[]
        if publication.exists():
            pub=cp.load(publication)
            if pub['manifest_sha256']!=fc.sha(mpath):raise ValueError('Invalid search publication')
            records=[verify_case(mpath,i+1) for i in range(len(m['groups']))]
        elif m['groups']:
            plan=dict(version=1,mode='independent_search',cwd=str(ROOT),workdir=str(batch),case_n=len(m['groups']),slots=threads,
                      python=sys.executable,runner=str(ROOT/'lib/case_pipeline.py'),
                      phases=[dict(step='4',sharded=True,count=len(m['groups']),command=[sys.executable,str(Path(__file__).resolve()),'--worker',str(mpath)])])
            fc.SearchSupervisor(plan,config).run()
            records=[verify_case(mpath,i+1) for i in range(len(m['groups']))]
        with ThreadPoolExecutor(max_workers=threads) as pool:after=list(pool.map(file_record,databases))
        if after!=m['databases']:raise ValueError('Database changed during search')
        temporary=Path(str(output)+'.tmp.'+uuid.uuid4().hex)
        with temporary.open('w') as merged:
            for r in records:
                with open(r['output']['path']) as stream:
                    for line in stream:
                        if line.strip() and not line.startswith('#'):merged.write(line)
        os.replace(temporary,output)
        cp.save(publication,dict(status='DONE',manifest_sha256=fc.sha(mpath),cases=len(records),output=file_record(output),completed=cp.now(),case_outputs=[r['output'] for r in records]))
        return True

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--worker',required=True);ap.add_argument('--case-id',type=int,required=True);args=ap.parse_args();worker(args.worker,args.case_id)
