"""Apply the first-round gate to durable representative search results from an off run."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import argparse
import csv
import hashlib
import json
import time
from pathlib import Path

from early_prefilter import POLICY, evaluate, taxonomy, write


def balanced_decision(record, n, hu, ai):
    """Diagnostic replacement of the summed-score winner and CHS by delta > 0."""
    selected = record.get('rule', {})
    cutoff = selected.get('delta_gt', 0)
    uncertain = False
    informative = False
    for level in record['levels']:
        if level['hU'] == 'NA':
            continue
        informative = True
        metrics = level['balanced']
        if metrics['M_' + str(n)] == 0:
            bit_out = level['result'][6] if len(level.get('result', ())) > 6 else None
            pure_ingroup = (metrics.get('SPECIES_EVIDENCE') == 'in_only'
                            and metrics.get('OUT_SPECIES') == 0
                            and bit_out in (0, 0.0, '0', '0.0', '0.00'))
            if not pure_ingroup:
                uncertain = True
            continue
        if (hu != -1 and level['hU'] < hu) or metrics['DELTA_' + str(n)] <= cutoff:
            continue
        if ai == -1 or level['AI_low'] >= ai:
            return 'pass'
        if level['AI_high'] >= ai:
            uncertain = True
    return 'unresolved' if uncertain or not informative else 'reject'


def write_balanced_comparison(out, results, thresholds):
    from early_prefilter import pf
    totals = {}
    path = out / 'balanced-decisions.tsv'
    with path.with_suffix('.tmp').open('w') as stream:
        table = csv.writer(stream, delimiter='\t', lineterminator='\n')
        table.writerow(['query','off_tree','n','decision'])
        for n in pf['BALANCED_N']:
            counts = dict(passed=0, unresolved=0, rejected=0, off_trees_excluded=0)
            for record in results:
                decision = balanced_decision(record, n, thresholds[0], thresholds[1])
                counts[{'pass':'passed','unresolved':'unresolved','reject':'rejected'}[decision]] += 1
                counts['off_trees_excluded'] += decision == 'reject' and bool(record['off_tree'])
                table.writerow([record['query'], ('NA' if record['off_tree'] is None else int(record['off_tree'])), n, decision])
            counts['proteins'] = member_counts(results, (balanced_decision(r,n,thresholds[0],thresholds[1]) for r in results))
            totals[n] = counts
    path.with_suffix('.tmp').replace(path)
    return totals


def member_counts(results, decisions):
    counts = {'pass':0, 'reject':0, 'unresolved':0}
    for record, decision in zip(results, decisions):
        counts[decision] += len(record['members'])
    return counts


def write_members(out, results, source, thresholds):
    from early_prefilter import pf
    from caller_steps import read_qid
    qid = source/'.hgtstart6/prepared/Query_sequences_id.txt'
    identities = {r[0]: r[2] for r in read_qid(qid)} if qid.is_file() else {}
    seen = set()
    dest = out/'member-decisions.tsv'
    with dest.with_suffix('.tmp').open('w') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        ns = pf['BALANCED_N']
        writer.writerow(['member','protein','taxid','search_rep','role','decision',*['N'+str(n) for n in ns]])
        for record in results:
            rep = record['query']
            if rep not in record['members']:
                raise ValueError('Representative absent from its group: '+rep)
            decisions = [balanced_decision(record,n,thresholds[0],thresholds[1]) for n in ns]
            for nid in record['members']:
                if nid in seen:
                    raise ValueError('Protein assigned to multiple representative groups: '+nid)
                seen.add(nid)
                writer.writerow([nid, identities.get(nid,'NA'), nid.rsplit('@@',1)[-1], rep,
                                 'representative' if nid == rep else 'member',record['decision'],*decisions])
    dest.with_suffix('.tmp').replace(dest)
    return len(seen)


def replay_queries(source, manifest, only):
    from caller_steps import read_qid
    from family_flow import family_scopes
    for gid, scope in family_scopes(source/'.hgtstart6', manifest['families']):
        rows = {r[0]:r for r in read_qid(scope/'Query_sequences_id.txt')} if only else {}
        with (scope/'groups/groups.tsv').open() as stream:
            for group in csv.reader(stream, delimiter='\t'):
                if not group or not group[0].isdigit():
                    continue
                rep = group[1]
                members = group[2].split(',')
                if only:
                    if len(rows[rep]) > 9 and rows[rep][9] == 'FLANKING':
                        yield None
                    else:
                        yield gid, rep, members, None, scope/'blastdir', []
                    continue
                proj = json.loads((scope/'filesdir/member_projections'/('g'+group[0]+'.json')).read_text())
                if rep != proj['representative']:
                    raise ValueError('Representative mismatch: '+rep)
                if proj.get('search_only'):
                    yield None
                    continue
                required = ['_2refseq_hmm']
                if not proj.get('ex_search_in_main_fallback'):
                    required.append('_2refseq_ex')
                evidence = {i['path']:i for i in proj['outputs'] if i['member']==rep and i.get('source_query')==rep}
                files = []
                for suffix in required:
                    rel = 'filesdir/'+rep+suffix
                    if rel not in evidence or not (scope/rel).is_file():
                        files = []
                        break
                    files.append((scope/rel, evidence[rel]['sha256']))
                yield gid, rep, members, bool(proj['tree_available']), None, files


def score_task(task, settings):
    from storage_cleanup import digest
    from prefilter_archive import read
    gid, rep, members, tree, archive, files = task
    paths = read(archive, rep) if archive else []
    for file, expected in files:
        if digest(str(file)) != expected:
            raise ValueError('Search evidence checksum mismatch: '+str(file))
        paths.append(file)
    record = evaluate(rep, paths, rep.rsplit('@@',1)[-1], *settings)
    record.update(family=gid, members=members, off_tree=tree)
    return record


def set_worker_settings(settings):
    global _worker_settings
    _worker_settings = settings


def score_worker(task):
    return score_task(task, _worker_settings)


def replay(args):
    source = Path(args.prefilter_from_off).resolve()
    out = Path(args.workdir).resolve()
    if out == source or source in out.parents or out in source.parents:
        raise ValueError('Replay needs a separate output directory')
    manifest = json.loads((source/'case_commands/manifest.json').read_text())
    params = manifest['config']['parameters']
    only = params.get('prefilter_only', False)
    required = [(1, ['case'+str(i+1) for i in range(manifest['case_n'])])]
    if not only:
        required.append((2, ['all']))
    for step, ids in required:
        for cid in ids:
            receipt = source/'.progress'/('step'+str(step))/cid
            if not receipt.is_file() or receipt.read_text().splitlines()[:1] != ['DONE']:
                raise ValueError('Waiting for complete off run: '+str(receipt))
    if str(params.get('prefilter','off')).lower() not in ('off','0','false','no'):
        raise ValueError('Replay source must have prefilter off')
    if out.exists() and any(out.iterdir()) and not (out/'replay-config.json').is_file():
        raise ValueError('Replay output directory already contains unrelated files')
    out.mkdir(parents=True,exist_ok=True)
    db = args.db or params['db']
    thresholds = [v if v is not None else params.get(k,default) for k,default,v in
                  [('pfhu',60,args.pfhu),('pfai',10,args.pfai),('pfchs',80,args.pfchs)]]
    rank = args.pfrank or params.get('pfrank','superkingdom')
    boundary = str(args.pft if args.pft is not None else params.get('pft','0'))
    skip = args.pfskip if args.pfskip is not None else params.get('pfskip',-1)
    min_rank = getattr(args, 'pfminrank', None) or params.get('pfminrank')
    if getattr(args,'pdelta',None) is not None:
        thresholds[1] = -1
    config = dict(source=str(source),db=str(db),thresholds=thresholds,rank=rank,boundary=boundary,
                  skip=skip,policy=POLICY,manifest=hashlib.sha256((source/'case_commands/manifest.json').read_bytes()).hexdigest())
    if min_rank is not None:
        config['min_rank'] = min_rank
    if getattr(args,'pdelta',None) is not None:
        config.update(delta=args.pdelta,delta_n=args.pdelta_n)
    config_path = out/'replay-config.json'
    if config_path.exists() and json.loads(config_path.read_text())!=config:
        raise ValueError('Replay input or thresholds changed; select a fresh output directory')
    write(config_path,config)
    tax = taxonomy(db,out/'taxonomy-cache')
    started = time.monotonic()
    workers = getattr(args, 'threads', 1)
    if workers < 1:
        raise ValueError('-th must be positive')
    tasks = list(replay_queries(source, manifest, only))
    counts = dict(passed=0, rejected=0, unresolved=0, flanking=0)
    counts['flanking'] = sum(task is None for task in tasks)
    tasks = [task for task in tasks if task is not None]
    delta_rule = (args.pdelta_n,args.pdelta) if getattr(args,'pdelta',None) is not None else None
    settings = (tax, thresholds, rank, boundary, skip, delta_rule, min_rank)
    if min(workers, len(tasks)) <= 1:
        results = [score_task(task, settings) for task in tasks]
    else:
        # The CLI loads taxonomy once. POSIX fork shares this read-only index
        # without pickling a copy per query or loading it once per worker.
        with ProcessPoolExecutor(max_workers=min(workers, len(tasks)),
                                 mp_context=multiprocessing.get_context('fork'),
                                 initializer=set_worker_settings, initargs=(settings,)) as pool:
            results = list(pool.map(score_worker, tasks))
    for record in results:
        counts[{'pass':'passed','reject':'rejected','unresolved':'unresolved'}[record['decision']]] += 1
    done = len(manifest['families'])
    path = out/'decisions.jsonl.tmp'
    with path.open('w') as f:
        for row in results:
            f.write(json.dumps(row,sort_keys=True)+'\n')
    path.replace(out/'decisions.jsonl')
    summary = dict(policy=POLICY,families_done=done,families_planned=len(manifest['families']),**counts,
                   off_trees=sum(bool(x['off_tree']) for x in results),
                   off_trees_excluded=sum(x['decision']=='reject' and bool(x['off_tree']) for x in results),
                   seconds_scoring_and_verification=round(time.monotonic()-started,3))
    summary['representatives_tested'] = len(results)
    summary['proteins_tested'] = write_members(out, results, source, thresholds)
    summary['proteins_by_decision'] = member_counts(results, (r['decision'] for r in results))
    metric_key = 'balanced_delta_gt_zero' if delta_rule is None or args.pdelta == 0 else 'balanced_delta_by_n'
    summary[metric_key] = write_balanced_comparison(out,results,thresholds)
    if only:
        summary.update(off_trees=None, off_trees_excluded=None, representatives_tested=len(results))
        for totals in summary[metric_key].values():
            totals['off_trees_excluded'] = None
    write(out/'summary.json',summary)
    return summary


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--prefilter-from-off', required=True)
    ap.add_argument('--workdir','-workdir',required=True)
    ap.add_argument('-db')
    ap.add_argument('-phu',dest='pfhu',type=float)
    ap.add_argument('-pdelta',type=float)
    ap.add_argument('-pdelta-n',type=int,choices=(1,3,5,10),default=3)
    ap.add_argument('-th','--threads', type=int, default=1)
    for option in ('pfhu','pfai','pfchs'):
        ap.add_argument('-'+option,type=float)
    ap.add_argument('-pfrank')
    ap.add_argument('-pfminrank', '--pfminrank', default=None)
    ap.add_argument('-pft')
    ap.add_argument('-pfskip',type=int)
    args = ap.parse_args(argv)
    import fcntl
    out = Path(args.workdir).resolve()
    source = Path(args.prefilter_from_off).resolve()
    if out==source or source in out.parents or out in source.parents:
        ap.error('Use a separate output directory')
    out.parent.mkdir(exist_ok=True,parents=True)
    with open(out.parent/('.'+out.name+'.replay.lock'),'a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        print(json.dumps(replay(args),sort_keys=True))
    return 0
