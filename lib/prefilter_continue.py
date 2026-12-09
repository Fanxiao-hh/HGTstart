"""Resume from a frozen first-round off checkpoint into an independent tree run."""
import argparse
import gzip
import json
import os
from pathlib import Path
import shutil

import caller_steps as cs
import family_flow as flow
import early_prefilter
import prefilter_archive
import round1_pool


def prepare_branch(args, mode, state, manifest):
    source = Path(args.trees_from_off)
    data = flow.load(source/'case_commands/manifest.json')
    if not data.get('candidate_checkpoint') or data['config']['parameters']['prefilter'] != 'off':
        raise ValueError('Source needs a --prefilter-only off checkpoint with candidate sequences')
    for cid in range(1,data['case_n']+1):
        if not flow.done(flow.receipt(source,1,cid)):
            raise ValueError('Off checkpoint incomplete for case '+str(cid))
    prepared = state/'prepared'
    if not prepared.is_symlink():
        prepared.symlink_to(source/'.hgtstart6/prepared',target_is_directory=True)
    old = source/'blastdir/prefilter'
    archive = state.parent/'blastdir/prefilter'
    archive.mkdir(parents=True,exist_ok=True)
    for name in ('Query_sequences_id.txt.gz','query-headers.tsv.gz','query-map.json'):
        if not (archive/name).exists():
            flow.link_or_copy(old/name,archive/name)
    data.pop('stages',None)
    data.update(candidate_checkpoint=False, config=flow.config(args,mode),
                max_active_cases=min(args.max_active_cases or data['max_active_cases'], data['case_n']),
                node_scratch=args.node_scratch)
    return flow.write_commands(args,data,manifest,mode)


def restore_unit(args,state,source,dest,group,rows,scratch,staging,ortho):
    if (dest/'outputs.json').is_file():
        return
    dest.parent.mkdir(parents=True,exist_ok=True)
    w=scratch/'family'
    fd=w/'filesdir'
    fd.mkdir(parents=True)
    a=flow.scoped(args,w)
    a.flank_state = state if (state/'prepared/flank-neighborhoods.sqlite3').is_file() else None
    a.step='all'
    a.family_group=group
    a.all_bucket_hits=True
    a.first_round_archive=w/'blastdir'
    a.prefilter_workdir=str(state/'shared')
    a.tree_queries=ortho.get('tree_queries',{})
    a.tree_source=ortho.get('tree_source',{})
    archive=source/'blastdir'
    pool=flow.load(archive/'pool.json')
    for name in ('Query_sequences_id.txt','Database_sequences_id.txt','primary.tsv','profile_search.json','query_orthology.json'):
        if (source/name).is_file():
            shutil.copyfile(source/name,w/name)
        elif name in ('Database_sequences_id.txt','primary.tsv'):
            import family_id_store
            raw_tbl = family_id_store.read_scope_table_bytes(source, name)
            if raw_tbl is not None:
                (w/name).write_bytes(raw_tbl)
    groups,_=cs.read_groups_tsv(source/'groups/groups.tsv')
    gdir=w/'groups/g0'
    r2=gdir/'round2'
    r2.mkdir(parents=True)
    shutil.copyfile(source/'groups/groups.tsv',w/'groups/groups.tsv')
    (w/'.merged.step1').touch()
    sequence_db=r2/'round2.faa'
    gates={}
    a.first_round_archive.mkdir()
    core_nids = getattr(args, 'core_nids', None) or frozenset()
    for rep,members,_ in groups:
        for member in members:
            (fd/member).symlink_to(state/'prepared/filesdir'/member)
        if len(rows[rep])>9 and rows[rep][9]=='FLANKING':
            continue
        if core_nids and members and all(m in core_nids for m in members):
            gates[rep] = early_prefilter.make_core_bypass_record(rep, members=members)
            continue
        paths=prefilter_archive.read(archive,rep)
        min_rank = getattr(args, 'pfminrank', None)
        if min_rank is None and getattr(args, 'mode_tag', '') == 'multigenomes':
            min_rank = 'phylum'
        gate=early_prefilter.evaluate(rep,paths,rep.rsplit('@@',1)[-1],
                early_prefilter.taxonomy(args.db,state/'shared/taxonomy-cache'),
                [args.pfhu,-1,args.pfchs],args.pfrank,args.pft,args.pfskip,(args.pdelta_n,args.pdelta),
                min_rank=min_rank)
        gates[rep]=gate
        if gate['decision']=='pass':
            rec=flow.load(archive/(rep+'.json'))
            for name in rec['files']:
                flow.link_or_copy(archive/name,a.first_round_archive/name)
            rec['decision']='pass'
            flow.atomic(a.first_round_archive/(rep+'.json'),json.dumps(rec))
    flow.atomic(r2/'early-gates.json',json.dumps(gates))
    need_pool=any(gates.get(rep,{}).get('decision')!='reject' for rep,_,_ in groups)
    if need_pool:
        stored=archive/'candidates.faa.gz'
        if flow.digest(stored)!=pool['sha256']:
            raise ValueError('Candidate pool checksum mismatch: '+str(stored))
        with gzip.open(stored,'rb') as src, sequence_db.open('wb') as out:
            shutil.copyfileobj(src,out,1<<20)
        if pool['sequences']:
            ok,_=round1_pool.build_round2(str(sequence_db),args.sst,args.th*args.pj)
            if not ok:
                raise RuntimeError('Could not index the saved candidate pool')
        else:
            flow.atomic(r2/'round2.empty.json',json.dumps(dict(
                status='all_queries_succeeded_no_selected_sequences',gid=0,queries=[r for r,_,_ in groups],
                selected_ids=0,sequence_count=0,round2_faa_sha256=flow.digest(sequence_db))))
    else:
        sequence_db.touch()
    (gdir/'search_db.faa').symlink_to(sequence_db)
    cs.step2_buildtree(a)
    flow.finish_family(a,state,group,rows,w,dest,staging,False,True)


def build_case(args,state,gids,data,rows,scratch,staging):
    if cs.prefilter_core_bypass_enabled(args) and getattr(args, 'core_nids', None) is None:
        args.core_nids = cs.load_step0_core_nids(
            state / 'prepared', rows, fls=getattr(args, 'fls', None),
            multi=data['config']['mode'].startswith('multi'),
        )
    source=Path(args.trees_from_off)/'.hgtstart6/families'
    for gid in gids:
        dest=state/'families'/str(gid)
        if (dest/'outputs.json').is_file():
            continue
        old=source/str(gid)
        receipt=flow.load(old/'outputs.json')
        ortho=flow.load(old/'query_orthology.json') if (old/'query_orthology.json').exists() else {}
        group=data['families'][gid]
        if 'unit_count' not in receipt:
            restore_unit(args,state,old,dest,group,rows,scratch,staging,ortho)
            continue
        for index,members in enumerate(ortho['orthology_groups']):
            rel=Path('units')/str(index)
            restore_unit(args,state,old/rel,dest/rel,(group[0],members),rows,scratch,staging,ortho)
        shutil.copyfile(old/'query_orthology.json',dest/'query_orthology.json')
        flow.atomic(dest/'outputs.json',json.dumps(receipt))


def main(argv):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trees-from-off',type=Path,required=True)
    p.add_argument('--workdir',type=Path,required=True)
    p.add_argument('-phu','-pfhu',dest='pfhu',type=float,required=True)
    p.add_argument('-pdelta',type=float,required=True)
    p.add_argument('-pdelta-n',type=int,choices=(1,3,5,10),default=3)
    p.add_argument('-pfminrank','--pfminrank',default=None)
    p.add_argument('-th',type=int,default=1)
    p.add_argument('-pj',type=int,default=1)
    p.add_argument('--case-id',type=int,default=0)
    p.add_argument('--step',choices=('all','0','1','2'),default='all')
    p.add_argument('--max-active-cases',type=int)
    p.add_argument('--node-scratch',action='store_true')
    p.add_argument('--resume',action='store_true')
    opt=p.parse_args(argv)
    source=opt.trees_from_off.resolve()
    root=opt.workdir.resolve()
    if source==root or source in root.parents or root in source.parents:
        raise ValueError('Choose a separate tree workdir')
    mp=source/'case_commands/manifest.json'
    cfg=flow.load(mp)['config']
    params=dict(cfg['parameters'])
    params.pop('prefilter_only',None)
    params.update(vars(opt))
    params.setdefault('mode_tag', cfg['mode'])
    params.update(prefilter='on',trees_from_off=str(source),workdir=str(root),case=0,
                  source_manifest_sha256=flow.digest(mp),quiet=False, finalize=False,
                  savestoragespace=False, target_resolved=None)
    root.mkdir(parents=True,exist_ok=True)
    flow.run(argparse.Namespace(**params),cfg['mode'],None)
    return 0
