"""Per-attempt errors and an honest on-demand status report (no scheduler guesses)."""
import argparse
from collections import Counter
from functools import wraps
import json
import os
from pathlib import Path
import socket
import sys
import time
import traceback
import uuid

def save(path,data):
    tmp=path.with_name(path.name+'.new');tmp.write_text(json.dumps(data,sort_keys=True));tmp.replace(path)

def tracked(function):
    @wraps(function)
    def wrapped(args,mode,*rest,**kwargs):
        root=Path(args.workdir).absolute();folder=root/'logs/hgtstart_status';folder.mkdir(parents=True,exist_ok=True)
        record=dict(attempt=uuid.uuid4().hex,mode=mode,step=str(args.step),case=getattr(args,'case_id',0),
            assembly=getattr(args,'step0_part',None),pid=os.getpid(),host=socket.gethostname(),
            started=time.time(),status='started',command=sys.argv,workdir=str(root))
        path=folder/(record['attempt']+'.json');save(path,record)
        try:
            result=function(args,mode,*rest,**kwargs)
        except BaseException as exc:
            trace=folder/(record['attempt']+'.traceback.txt');trace.write_text(traceback.format_exc())
            record.update(status='failed',finished=time.time(),error=type(exc).__name__+': '+str(exc),traceback=str(trace))
            save(path,record)
            print('[HGTstart FAILED] step=%s case=%s assembly=%s: %s; details=%s; use hgtstart --status --workdir %s' %
                (record['step'],record['case'],record['assembly'],record['error'],path,root),file=sys.stderr,flush=True)
            raise
        else:
            record.update(status='returned',finished=time.time());save(path,record);return result
    return wrapped

def report(root):
    root=Path(root).absolute();latest={};bad=[]
    for p in sorted((root/'logs/hgtstart_status').glob('*.json')):
        try:r=json.loads(p.read_text())
        except (OSError,ValueError) as exc:bad.append(dict(path=str(p),error=str(exc)));continue
        key=(r['step'],str(r['case']),str(r['assembly']))
        if key not in latest or r['started']>latest[key]['started']:latest[key]=r
    native={};failed=[]
    for p in sorted((root/'.progress').glob('step*/*')):
        if not p.is_file():continue
        lines=p.read_text().splitlines();status=lines[0] if lines else 'EMPTY'
        native.setdefault(p.parent.name,Counter())[status]+=1
        if status.startswith('FAILED'):failed.append(str(p))
    errors=[r for r in latest.values() if r['status']=='failed']
    unverified=[r for r in latest.values() if r['status']=='started']
    final=root/'.progress/step2/all'
    final_done=final.is_file() and final.read_text().splitlines()[:1]==['DONE']
    status='blocked' if errors or failed or bad else ('completed' if final_done else 'incomplete')
    import worker_policy
    return dict(step1_live=worker_policy.snapshot(root),status=status,workdir=str(root),native_receipts=native,failed_receipts=failed,errors=errors,
        unreadable_status=bad,started_attempts_activity_unverified=unverified,
        note='A started receipt does not prove a live job. No scheduler state inferred. Completion requires native final DONE.')

def main(argv=None):
    p=argparse.ArgumentParser();p.add_argument('--status',action='store_true');p.add_argument('--workdir',required=True);p.add_argument('--json',action='store_true')
    args=p.parse_args(argv);result=report(args.workdir)
    if args.json:print(json.dumps(result,indent=2))
    else:
        print('HGTstart status: '+result['status'].upper())
        print('Workdir: '+result['workdir']);print('Native receipts: '+json.dumps(result['native_receipts']))
        for r in result['step1_live']:
            print('case {case}: {phase}, {elapsed_seconds}s elapsed, {last_event_seconds}s since event, '
                  '{finished_families}/{families} families'.format(**r)
                  + (', <=%s/%s units left' % (r['available'], r['units']) if r.get('units') else '')
                  + (' [over projection]' if r['over_projection'] else '')
                  + (' [activity unverified]' if r['activity_unverified'] else ''))
        for r in result['errors']:print('FAILED step=%s case=%s assembly=%s: %s; traceback=%s' %(r['step'],r['case'],r['assembly'],r['error'],r['traceback']))
        for path in result['failed_receipts']:print('FAILED receipt: '+path)
        if result['started_attempts_activity_unverified']:print('Started attempts need scheduler/liveness verification; not assumed running.')
        print(result['note'])
    return 1 if result['status']=='blocked' else 0
