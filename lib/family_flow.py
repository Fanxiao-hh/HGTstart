"""Three public stages. Each family has one writer and one restart checkpoint."""
import argparse
import copy
import errno
import hashlib
import fcntl
import heapq
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import sys
import time
import tempfile
from contextlib import contextmanager, ExitStack

import caller_steps as cs
import case_balance
import worker_policy as wp


def atomic(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp.%d' % os.getpid())
    tmp.write_text(text)
    os.replace(tmp, path)


def load(path):
    return json.loads(path.read_text())


import threading
_LOCK_TLS = threading.local()


@contextmanager
def locked(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    held = getattr(_LOCK_TLS, 'held', None)
    if held is None:
        held = set()
        _LOCK_TLS.held = held
    key = os.path.realpath(str(path))
    if key in held:
        yield
        return
    with path.open('a') as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        held.add(key)
        try:
            yield
        finally:
            held.discard(key)


def storage_options(parser):
    parser.add_argument('--tail-helpers', type=int, default=argparse.SUPPRESS,
                        help='Step 0: maximum extra finished workers per active MMseqs singleton (0-8)')
    parser.add_argument('--lean-scratch', action='store_true', default=argparse.SUPPRESS,
                        help='Materialize MMseqs unit scans on claim and discard temporary caches sooner')
    parser.add_argument('--case-history', default=argparse.SUPPRESS,
                        help='Step 0: JSONL of successful Step 1 cases for time calibration')
    parser.add_argument('--case-cpus', type=int, default=argparse.SUPPRESS,
                        help='CPUs per Step 1 worker for time projection (default: th times pj)')
    parser.add_argument('--balance-workers', action='store_true', default=argparse.SUPPRESS,
                        help='Use part of the case budget for cooperative workers on large typed families')
    parser.add_argument('--max-active-cases', type=int, default=None,
                        help='optional cap on concurrent Step 1 cases in this workdir (default: all cases)')
    parser.add_argument('--step2-part', metavar='prepare|NUMBER|flank:K|annotate|species:K|finalize|merge', default=argparse.SUPPRESS,
                        help='distributed Step 2: prepare, shard 1..N, per-species flank:1..M, global annotate, per-species species:1..M, finalize, or merge')
    parser.add_argument('-pdelta', '--pdelta', type=float, default=argparse.SUPPRESS,
                        help=argparse.SUPPRESS)
    parser.add_argument('-pdelta-n', '--pdelta-n', type=int, choices=(1,3,5,10), default=argparse.SUPPRESS,
                        help=argparse.SUPPRESS)
    parser.add_argument('--prefilter-only', action='store_true', default=argparse.SUPPRESS,
                        help=argparse.SUPPRESS)
    parser.add_argument('--node-scratch', action='store_true',
                        help='place temporary pools in scheduler-provided node scratch')
    parser.add_argument('--unit-worker', action='store_true', default=argparse.SUPPRESS,
                        help=argparse.SUPPRESS)


@contextmanager
def storage_slot(state, cid, count, node_scratch):
    """Acquire a reusable workspace before writing even the scan FASTA."""
    slots = state / 'slots'
    slots.mkdir(exist_ok=True)
    base = slots
    if node_scratch:
        local = next((os.environ[k] for k in ('HGTSTART_NODE_SCRATCH', 'SLURM_TMPDIR',
                                              'LSB_JOB_TMPDIR', 'TMPDIR') if os.environ.get(k)), None)
        if not local or not Path(local).is_dir() or Path(local).stat().st_dev == state.stat().st_dev:
            raise RuntimeError('Set HGTSTART_NODE_SCRATCH to a node-local filesystem distinct from the workdir')
        key = hashlib.sha256(str(state.resolve()).encode()).hexdigest()
        base = Path(local) / ('hgtstart6-%d-%s' % (os.getuid(), key))
        base.mkdir(mode=0o700, exist_ok=True)
    while True:
        for offset in range(count):
            index = (cid - 1 + offset) % count
            with (slots / ('%d.lock' % index)).open('a') as stream:
                try:
                    fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                scratch = base / ('slot%d' % index)
                staging = slots / ('publish%d' % index)
                # Reclaim this slot's abandoned attempt before another family starts.
                remove(scratch)
                remove(staging)
                scratch.mkdir(mode=0o700)
                previous = cs._storage_lock_fds
                cs._storage_lock_fds = (*previous, stream.fileno())
                try:
                    yield scratch, staging
                finally:
                    cs._storage_lock_fds = previous
                    remove(scratch)
                    remove(staging)
                return
        time.sleep(0.20 + (cid % 17) * 0.019)


def allocate(groups, requested):
    count = min(len(groups), requested or 1)
    if not count:
        raise ValueError('No source families in prepared inputs')
    cases = [[] for _ in range(count)]
    loads = [(0, cid) for cid in range(count)]
    for gid in sorted(range(len(groups)), key=lambda i: -len(groups[i][1])):
        size, cid = heapq.heappop(loads)
        cases[cid].append(gid)
        heapq.heappush(loads, (size + len(groups[gid][1]), cid))
    return cases


def scoped(args, directory):
    a = copy.copy(args)
    a.workdir = str(directory)
    a.qid_file = str(directory / 'Query_sequences_id.txt')
    a.groups_tsv = str(directory / 'groups/groups.tsv')
    a.case = a.case_id = 0
    a.resume = False
    return a


def selectors(argv):
    base = []
    it = iter(argv)
    for token in it:
        name, equals, _ = token.partition('=')
        clean_name = name.lstrip('-')
        if clean_name in ('unit-worker', 'balance-workers') and name.startswith('-'):
            continue
        if clean_name in ('step', 'case', 'case-id', 'workdir', 'step0-part', 'step2-part', 'case-history', 'case-cpus', 'tail-helpers') and name.startswith('-'):
            if not equals:
                next(it)
        else:
            base.append(token)
    return base


IGNORED_RUNTIME_PARAMETERS = frozenset({
    'case_history', 'case_cpus', 'balance_workers', 'tail_helpers', 'lean_scratch',
    'step0_part', 'step2_part', 'step', 'case', 'case_id', 'th', 'pj', 'resume', 'force', 'quiet',
    'target_resolved', 'hid_species', 'max_active_cases', 'node_scratch', 'savestoragespace', 'finalize',
    'representative_round1', 'case_ex_lookup', 'case_vog_lookup', 'case_main_lookup',
    'case_merged_main_lookup', 'pool_cache_dir', 'unit_worker', '_progress7', 'skip_vogscan', 'partial_trees_dir',
    'au_test', 'au_replicates', 'au_threads',
    'core_nids', 'core_bypass_reps', 'core_bypass_members',
    '_cached_cohort_lca', 'dual_scope_core_nids', 'cohort_lca_taxid', 'cohort_distinct_taxids',
})


PREFILTER_TUNABLE_PARAMETERS = frozenset({
    'prefilter', 'pfhu', 'pfai', 'pfchs', 'pfskip', 'pft', 'pfrank', 'pfminrank', 'pdelta', 'pdelta_n',
})


def config(args, mode):
    return {'mode': mode, 'parameters': {k: v for k, v in vars(args).items() if k not in IGNORED_RUNTIME_PARAMETERS}}


def remove(path):
    if path.is_symlink() or path.is_file():
        path.unlink()
    elif path.is_dir():
        shutil.rmtree(path)


def prepare(args, mode, split, state, manifest):
    if manifest.exists():
        return reconcile_prefilter_retune(args, mode, state.parent, state, manifest, load(manifest))
    if getattr(args, 'trees_from_off', None):
        from prefilter_continue import prepare_branch
        return prepare_branch(args, mode, state, manifest)
    prep = state / 'prepared'
    remove(prep)
    prep.mkdir()
    a = scoped(args, prep)
    split(a)
    cs.step0_annotate(a)
    cs.step0_coregene(a)
    return finish_prepare(args, mode, state, manifest, prep, a)


def finish_prepare(args, mode, state, manifest, prep, a):
    rows = cs.read_qid(a.qid_file)
    groups, _ = cs.group_by_clust(rows, a)
    members = [nid for _, ids in groups for nid in ids]
    if getattr(args,'prefilter_only',False) or str(getattr(args,'prefilter','off')).lower() in ('on','1','true','yes'):
        from prefilter_archive import publish_queries
        publish_queries(Path(a.qid_file), state.parent/'blastdir/prefilter', config(args,mode))
    if len(set(members)) != len(members) or set(members) != {r[0] for r in rows}:
        raise ValueError('Family assignment differs from query IDs')
    screen_digest = None
    if mode in ('singleseq', 'multiseqs'):
        import flank_swissprot as swiss
        # Only load the lineage database if a query actually produced hits.
        from functools import lru_cache
        @lru_cache(maxsize=1)
        def rank_reader():
            return swiss.rank_reader(a.db, a.taxonresolution)
        groups = swiss.prepare(a, rows, groups, lambda tid: rank_reader()(tid))
        screen_digest = digest(prep / swiss.SCREEN)
    orthology = None
    if getattr(args, 'clust', None) == 'hog+revolutionhtl':
        import query_orthology
        orthology = query_orthology.database_info(a, rows)
    cases, schedule = case_balance.prepare(groups, args, mode, prep, orthology is not None)
    slots = len(schedule['workers'])
    if slots > len(cases):
        print('Step 1: %d primary cases and %d cooperative workers' % (len(cases), slots - len(cases)))
    if args.case > slots:
        print('Using %d non-empty cases for %d families' % (len(cases), len(groups)))
    for name in ('.gmmtmp', 'global_mmseqs_all_seqs.fasta', 'global_mmseqs_rep_seq.fasta',
                 'global_mmseqs_cluster.tsv'):
        remove(prep / 'groups' / name)
    data = dict(schema=6, representative_scans=True, representative_round1=True, config=config(args, mode), families=groups, cases=cases,
                requested=args.case or 1, case_n=len(cases),
                case_schedule=schedule, max_active_cases=min(args.max_active_cases or slots, slots),
                node_scratch=args.node_scratch)
    if getattr(args, 'tail_helpers', 0):
        data['tail_helpers'] = args.tail_helpers
    if getattr(args, 'lean_scratch', False):
        data['lean_scratch'] = True
    if getattr(args,'prefilter_only',False):
        data['candidate_checkpoint'] = True
    if screen_digest:
        data['flank_screen_sha256'] = screen_digest
    if orthology is not None:
        data['query_orthology'] = orthology
    return write_commands(args, data, manifest, mode)


def write_commands(args, data, manifest, mode):
    cases = data['cases']
    # Preserve the launch directory for input paths relative to it.
    prefix = 'cd ' + shlex.quote(os.getcwd()) + ' && '
    params = [str(Path(cs.BASE_DIR) / 'hgtstart')]
    if not getattr(args, 'trees_from_off', None):
        params.extend(['-mode', mode])
    params += selectors(sys.argv[1:])
    cmd = prefix + ' '.join(map(shlex.quote, params + ['--workdir', args.workdir]))
    schedule = data.get('case_schedule')
    slots = len(schedule['workers']) if schedule else len(cases)
    if schedule:
        atomic(manifest.parent / 'step1.predictions.tsv', case_balance.table(schedule))
        advice = wp.advise(args, data)
        atomic(manifest.parent / 'step1.resources.tsv', advice)
        print('[Step 1] Suggested per-worker layouts (check RAM, no automatic changes):')
        for line in advice.splitlines()[1:]:
            label, th, pj, _ = line.split('\t')
            print('  %s: -th %s -pj %s' % (label, th, pj))
    for step, lines in [(1, [cmd + ' --step 1 --case-id %d' % i for i in range(1, slots+1)]),
                        (2, [cmd + ' --step 2'])]:
        if step == 2 and getattr(args, 'prefilter_only', False):
            continue
        data.setdefault('stages', []).append({'step': str(step), 'count': len(lines),
                                               'sharded': step == 1,
                                               'path': str(manifest.parent / ('step%d.commands.sh' % step))})
        atomic(manifest.parent / ('step%d.commands.sh' % step), '#!/bin/sh\n# One command per worker.\nset -e\n' + '\n'.join(lines) + '\n')
    atomic(manifest, json.dumps(data))
    return data


def digest(path):
    return cs.storage_cleanup.digest(str(path))


def _is_pure_core_members(members, core_nids):
    """True iff `members` is non-empty and 100% of its members belong to Step-0 foreground `CORE`."""
    return bool(core_nids and members and all(n in core_nids for n in members))


def plan_scans(args, state, gids, families, decisions, scratch, core_nids=frozenset()):
    """Select each representative once, before constructing the Pfam scan FASTA."""
    by_family = {}
    for gid in gids:
        if (state / 'families' / str(gid) / 'outputs.json').is_file():
            continue
        hog, members = families[gid]
        if gid in decisions:
            parts = [(g[0], g) for g in decisions[gid]['groups']]
        elif _is_pure_core_members(members, core_nids):
            rep = hog.removeprefix('__nohog__:') if hog.startswith('__nohog__:') else members[0]
            parts = [(rep, members)]
        elif args.clust == 'hog+mmseqs' and len(members) > 1:
            with tempfile.TemporaryDirectory(dir=scratch) as tmp:
                fa = Path(tmp) / 'members.fa'
                cs.write_members_fasta(state / 'prepared/filesdir', members, fa)
                parts = cs.cluster_family(args, str(fa), tmp)
        else:
            rep = hog.removeprefix('__nohog__:') if hog.startswith('__nohog__:') else members[0]
            parts = [(rep, members)]
        if (sorted(n for rep, group in parts for n in group) != sorted(members)
                or any(rep not in group for rep, group in parts)):
            raise ValueError('Invalid representative assignment for family ' + str(gid))
        by_family[gid] = parts
    return by_family


def scan_case(args, state, gids, groups, folder, plans=None, scan_ids=None, core_nids=frozenset()):
    """Load Pfam once per case and stream hits into family-owned tables."""
    remove(folder)
    pending = [gid for gid in gids if not (state / 'families' / str(gid) / 'outputs.json').exists()]
    if not pending:
        return
    eff_core = core_nids or getattr(args, 'core_nids', None) or frozenset()
    folder.mkdir()
    source = folder / 'query.faa'
    owners = {}
    with source.open('wb') as dst:
        for gid in pending:
            if _is_pure_core_members(groups[gid][1], eff_core):
                continue
            (folder / str(gid)).touch()
            if scan_ids and gid in scan_ids:
                selected = scan_ids[gid]
            elif plans is not None:
                selected = [rep for rep, sub_m in plans[gid] if not _is_pure_core_members(sub_m, eff_core)]
            else:
                selected = groups[gid][1]
            for nid in selected:
                owners[nid] = gid
                with (state / 'prepared/filesdir' / nid).open('rb') as src:
                    shutil.copyfileobj(src, dst)
    if not owners:
        source.unlink()
        return
    print('[step1] Pfam hmmscan input: %d sequences from %d pending members in %d families'
          % (len(owners), sum(len(groups[g][1]) for g in pending), len(pending)), flush=True)
    table = folder / 'hits.tbl'
    pfam = getattr(args, 'pfam_db', None) or str(Path(args.db) / 'routinedatabase/pfam/Pfam.hmm')
    cs.run([cs.find_tool('hmmscan'), '--cpu', str(args.th * args.pj),
            '--tblout', str(table), '-o', os.devnull, pfam, str(source)])
    source.unlink()
    # hmmscan emits successive rows for the same query together.
    pfam_hit_gids = set()
    with table.open() as hits, ExitStack() as target:
        last = stream = None
        for line in hits:
            if not line.strip() or line.startswith('#'):
                continue
            fld = line.split(None, 5)
            nid = fld[2]
            gid = owners[nid]
            if len(fld) >= 5:
                try:
                    if float(fld[4]) <= 1e-5:
                        pfam_hit_gids.add(gid)
                except ValueError:
                    pass
            if gid != last:
                target.close()
                stream = target.enter_context((folder / str(gid)).open('a'))
                last = gid
            stream.write(line)
    table.unlink()

    # Goldmine 3: Batch-scan viruses.hmm ONCE per case for all no-HOG + no-Pfam orphan families
    # instead of spawning ~24 separate full-library hmmscan processes inside buildhog.
    vog_hmm = Path(args.db) / 'routinedatabase/vog/viruses.hmm'
    if vog_hmm.is_file():
        orphan_gids = [
            gid for gid in pending
            if groups[gid][0].startswith('__nohog__')
            and not _is_pure_core_members(groups[gid][1], eff_core)
            and gid not in pfam_hit_gids
            and (not scan_ids or gid not in scan_ids)
        ]
        if orphan_gids:
            vog_src = folder / 'vog_query.faa'
            vog_owners = {}
            with vog_src.open('wb') as vdst:
                for gid in orphan_gids:
                    (folder / ('%d.vog' % gid)).touch()
                    selected = (
                        groups[gid][1]
                        if plans is None
                        else [rep for rep, sub_m in plans[gid] if not _is_pure_core_members(sub_m, eff_core)]
                    )
                    for nid in selected:
                        vog_owners[nid] = gid
                        with (state / 'prepared/filesdir' / nid).open('rb') as sfp:
                            shutil.copyfileobj(sfp, vdst)
            if vog_owners:
                print('[step1] batch VOG hmmscan input: %d orphan sequences across %d families'
                      % (len(vog_owners), len(orphan_gids)), flush=True)
                vog_tbl = folder / 'vog_hits.tbl'
                cs.run([cs.find_tool('hmmscan'), '--cpu', str(args.th * args.pj),
                        '--tblout', str(vog_tbl), '-o', os.devnull, str(vog_hmm), str(vog_src)])
                vog_src.unlink()
                with vog_tbl.open() as vhits, ExitStack() as vtarget:
                    vlast = vstream = None
                    for line in vhits:
                        if not line.strip() or line.startswith('#'):
                            continue
                        nid = line.split(None, 3)[2]
                        gid = vog_owners.get(nid)
                        if gid is None:
                            continue
                        if gid != vlast:
                            vtarget.close()
                            vstream = vtarget.enter_context((folder / ('%d.vog' % gid)).open('a'))
                            vlast = gid
                        vstream.write(line)
                vog_tbl.unlink()
            else:
                vog_src.unlink(missing_ok=True)


def _family_diamond_queries(args, rows, members, plan):
    if not members:
        return []
    core_nids = getattr(args, 'core_nids', None) or frozenset()
    if _is_pure_core_members(members, core_nids):
        return []
    is_flank = lambda n: len(rows[n]) > 9 and rows[n][9] == 'FLANKING'
    if all(is_flank(n) for n in members):
        return []
    only = getattr(args, 'prefilter_only', False)
    pf_on = str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes')
    flank_group = any(is_flank(n) for n in members)
    use_round1 = bool(only or flank_group or pf_on)
    rep_r1 = bool(only or getattr(args, 'representative_round1', False))
    if use_round1 and not rep_r1:
        candidates = members
    elif plan is not None:
        candidates = [rep for rep, sub_m in plan if not _is_pure_core_members(sub_m, core_nids)]
    else:
        return []
    return [q for q in candidates if not is_flank(q)]


def _reusable_case_ex_batch(case_dir, queries, exdb, qid_sha, all_hits):
    if not case_dir.is_dir():
        return None
    import ex_batch
    listing = Path(exdb) / 'subdb_list.txt'
    buckets = [ln.split('\t')[0] for ln in listing.read_text().splitlines() if ln.strip()]
    for cand in sorted(case_dir.iterdir()):
        receipt_p = cand / '.step2_inputs.json'
        if not cand.is_dir() or not receipt_p.is_file():
            continue
        try:
            rec = load(receipt_p)
            if rec.get('query_annotations_sha256') != qid_sha:
                continue
            if (rec.get('database', {}).get('cap') == 'all-bucket-targets') != bool(all_hits):
                continue
            fp = rec['fingerprint']
            batch_size = int(rec['database']['batch_size'])
            rep_map = {r['rep']: (r['gid'], r['token']) for r in rec.get('representatives', ())}
            if not all(q in rep_map for q in queries):
                continue
            lookup = {}
            ok = True
            for q in queries:
                q_idx, token = rep_map[q]
                bdir = cand / '.exdb_step2' / fp / ('batch%05d' % (q_idx // batch_size))
                if not bdir.is_dir() or not all(
                        ex_batch.complete(str(bdir), b, query_token=token, all_hits=all_hits) for b in buckets):
                    ok = False
                    break
                lookup[q] = (str(bdir), token, q_idx)
            if ok:
                return {'batch_root': str(cand), 'lookup': lookup}
        except Exception:
            continue
    return None


def ex_case(args, state, cid, gids, families, rows, plans, decisions, scratch):
    '''Batch DIAMOND EX 124-bucket search once per Step 1 case across all pending families.'''
    if plans is None:
        return None
    engine = (getattr(args, 'sst', None) or 'diamond').lower()
    if engine not in ('diamond', 'auto'):
        return None
    import ex_families
    exdb = ex_families.search_dir(args.db)
    if not os.path.isfile(os.path.join(exdb, 'subdb_list.txt')):
        return None
    queries = []
    seen = set()
    for gid in gids:
        parent = state / 'families' / str(gid)
        if (parent / 'outputs.json').is_file() or gid not in plans:
            continue
        record = decisions.get(gid)
        if record and 'orthology_groups' in record:
            units = record['orthology_groups']
            group_index = {nid: i for i, m in enumerate(units) for nid in m}
            unit_plans = [[] for _ in units]
            for rep, sub in plans[gid]:
                unit_plans[group_index[rep]].append((rep, sub))
            for i, unit_members in enumerate(units):
                if (parent / 'units' / str(i) / 'outputs.json').is_file():
                    continue
                for q in _family_diamond_queries(args, rows, unit_members, unit_plans[i]):
                    if q not in seen:
                        seen.add(q)
                        queries.append(q)
        else:
            for q in _family_diamond_queries(args, rows, families[gid][1], plans[gid]):
                if q not in seen:
                    seen.add(q)
                    queries.append(q)
    if not queries:
        return None
    import ex_step2
    only = getattr(args, 'prefilter_only', False)
    pf_on = str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes')
    all_hits = bool(getattr(args, 'representative_round1', False) or only or pf_on)
    qid_file = state / 'prepared/Query_sequences_id.txt'
    qid_sha = ex_step2._sha(qid_file)
    batch_id = hashlib.sha256('\n'.join(queries).encode()).hexdigest()[:16]
    if only:
        batch_root = scratch / 'ex_case' / batch_id
    else:
        case_dir = state / 'case_ex_batches' / ('case%d' % cid)
        reused = _reusable_case_ex_batch(case_dir, queries, exdb, qid_sha, all_hits)
        if reused is not None:
            print('[step1] reusing verified case EX batch for %d pending queries in case %d' % (len(queries), cid), flush=True)
            return reused
        tag = ('all-hits-' if all_hits else 'top-') + batch_id
        batch_root = case_dir / tag
    g0 = batch_root / 'groups/g0'
    g0.mkdir(parents=True, exist_ok=True)
    placeholder = g0 / 'search_db.faa'
    if not placeholder.is_file():
        atomic(placeholder, '>placeholder\nMA\n')
    scoped_args = copy.copy(args)
    scoped_args.workdir = str(batch_root)
    scoped_args.qid_file = str(qid_file)
    scoped_args.all_bucket_hits = all_hits
    scoped_args.case_id = cid
    scoped_args.resume = False
    query_groups = [(q, [q], 0) for q in queries]
    print('[step1] shared case EX batch search: %d queries across %d families in case %d'
          % (len(queries), len(gids), cid), flush=True)
    raw_lookup = ex_step2.prepare(
        scoped_args, query_groups, list(range(len(queries))),
        str(state / 'prepared/filesdir'), str(batch_root / 'groups'),
        exdb, cs.BASE_DIR, cs.block('buildtree'), cs.run,
        threads=max(1, args.th * args.pj))
    if set(raw_lookup) != set(range(len(queries))):
        raise RuntimeError('Incomplete case EX batch lookup in case %d' % cid)
    return {'batch_root': str(batch_root),
            'lookup': {queries[i]: (raw_lookup[i][0], raw_lookup[i][1], i) for i in range(len(queries))}}


def vog_case(args, state, cid, gids, families, rows, plans, decisions, scratch):
    """Batch VOG viral library search once per Step 1 case across all pending round1 queries."""
    if plans is None:
        return None
    import round1_pool
    vog_faa = round1_pool.vog_library(args.db)
    if not vog_faa or not os.path.isfile(vog_faa):
        return None
    engine = (getattr(args, 'sst', None) or 'diamond').lower()
    if engine == 'auto':
        engine = 'diamond'
    if engine == 'diamond' and not os.path.isfile(vog_faa + '.dmnd'):
        return None
    if engine not in ('diamond', 'mmseqs'):
        return None
    queries = []
    seen = set()
    for gid in gids:
        parent = state / 'families' / str(gid)
        if (parent / 'outputs.json').is_file() or gid not in plans:
            continue
        record = decisions.get(gid)
        if record and 'orthology_groups' in record:
            units = record['orthology_groups']
            group_index = {nid: i for i, m in enumerate(units) for nid in m}
            unit_plans = [[] for _ in units]
            for rep, sub in plans[gid]:
                unit_plans[group_index[rep]].append((rep, sub))
            for i, unit_members in enumerate(units):
                if (parent / 'units' / str(i) / 'outputs.json').is_file():
                    continue
                for q in _family_diamond_queries(args, rows, unit_members, unit_plans[i]):
                    if q not in seen:
                        seen.add(q)
                        queries.append(q)
        else:
            for q in _family_diamond_queries(args, rows, families[gid][1], plans[gid]):
                if q not in seen:
                    seen.add(q)
                    queries.append(q)
    if len(queries) < 2:
        return None
    from importlib.machinery import SourceFileLoader
    bt_mod = SourceFileLoader('_bt_vog_case', cs.block('buildtree')).load_module()
    batch_id = hashlib.sha256(('\n'.join(queries) + '\n' + engine).encode()).hexdigest()[:16]
    vdir = scratch / 'vog_case' / batch_id
    vdir.mkdir(parents=True, exist_ok=True)
    q_faa = vdir / 'queries.faa'
    tok_to_q = {}
    with q_faa.open('w') as qout:
        for q in queries:
            src_p = state / 'prepared/filesdir' / q
            with src_p.open() as sfp:
                hdr = sfp.readline().strip()
                seq = ''.join(ln.strip() for ln in sfp if not ln.startswith('>'))
            tok = hdr[1:].split()[0] if hdr.startswith('>') and hdr[1:].split() else q
            tok_to_q[tok] = q
            qout.write('>%s\n%s\n' % (tok, seq))
    raw_tsv = vdir / 'vog_raw.tsv'
    eff_th = max(1, int(args.th * args.pj))
    ev = float(getattr(args, 'evalue', 1e-5))
    print('[step1] shared case VOG batch search: %d queries in case %d' % (len(queries), cid), flush=True)
    if engine == 'mmseqs':
        tdb = bt_mod.vog_mmseqs_index(str(vog_faa), eff_th)
        bt_mod.run_mmseqs(str(q_faa), tdb, str(raw_tsv), str(vdir / 'mm_tmp'), eff_th, 10000, ev)
        remove(vdir / 'mm_tmp')
    else:
        bt_mod.run_diamond(str(q_faa), str(vog_faa) + '.dmnd', str(raw_tsv), eff_th, 10000, ev)
    split_dir = vdir / 'per_query'
    split_dir.mkdir(exist_ok=True)
    per_q = {q: [] for q in queries}
    if raw_tsv.is_file():
        with raw_tsv.open() as rfh:
            for ln in rfh:
                if ln.strip():
                    qtok = ln.split('\t', 1)[0]
                    qname = tok_to_q.get(qtok)
                    if qname is not None:
                        per_q[qname].append(ln)
        raw_tsv.unlink()
    q_faa.unlink(missing_ok=True)
    lookup = {}
    for q in queries:
        out_p = split_dir / (q + '.tsv')
        out_p.write_text(''.join(per_q[q]))
        lookup[q] = str(out_p)
    return lookup


def _copytree_preserve_hardlinks(src, dst):
    """Copy directory tree across filesystems while preserving intra-tree hardlinks as single inodes."""
    seen_inodes = {}

    def _copy_func(s, d):
        st = os.stat(s)
        key = (st.st_dev, st.st_ino)
        if st.st_nlink > 1 and key in seen_inodes and os.path.exists(seen_inodes[key]):
            try:
                os.link(seen_inodes[key], d)
                return d
            except OSError:
                pass
        shutil.copy2(s, d)
        if st.st_nlink > 1:
            seen_inodes[key] = d
        return d

    shutil.copytree(src, dst, symlinks=True, copy_function=_copy_func)


def _bypass_pure_core_scope(args, state, gid, group, rows, scratch, staging, orthology=None, plan=None, dest=None, is_unit=False):
    """Commit a pure Step-0 CORE family/unit directly without homology search, MSA, or tree building."""
    import early_prefilter
    dest = dest or (state / 'families' / str(gid))
    if (dest / 'outputs.json').is_file():
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    w = scratch / 'family'
    remove(w)
    fd = w / 'filesdir'
    (fd / 'member_projections').mkdir(parents=True)
    a = scoped(args, w)
    a.family_group = group
    a.all_bucket_hits = getattr(args, 'representative_round1', False)
    archive_run = bool(a.all_bucket_hits and cs.prefilter_core_bypass_enabled(a))
    a.first_round_archive = w / 'blastdir' if archive_run else None
    a.savestoragespace = False
    a.prefilter_workdir = str(state / 'shared')
    a.step = 'all'
    ids = list(group[1])
    for nid in ids:
        (fd / nid).symlink_to(state / 'prepared/filesdir' / nid)
    cs.write_qid(a.qid_file, [list(rows[nid]) for nid in ids])
    if orthology is not None:
        a.orthology_subgroups = orthology.get('groups', [ids])
        a.tree_queries = orthology.get('tree_queries', {})
        a.tree_source = orthology.get('tree_source', {})
        if not is_unit:
            atomic(w / 'query_orthology.json', json.dumps(orthology))
    if plan is not None:
        subgroups = list(plan)
    else:
        hog = group[0]
        rep = hog.removeprefix('__nohog__:') if hog.startswith('__nohog__:') else ids[0]
        subgroups = [(rep, ids)]
    (w / 'groups/g0').mkdir(parents=True, exist_ok=True)
    with (w / 'groups/g0/groups.tsv').open('w') as g0f, (w / 'groups/groups.tsv').open('w') as gf:
        for s_idx, (rep, sub_m) in enumerate(subgroups):
            g0f.write('%d\t%s\t%s\n' % (s_idx, rep, ','.join(sub_m)))
            gf.write('%d\t%s\t%s\t0\n' % (s_idx, rep, ','.join(sub_m)))
    cs.stamp_qid_reps(a.qid_file, [group], str(w / 'groups'), a.clust)
    atomic(w / 'profile_search.json', json.dumps({'method': 'step0_core_bypass', 'queries': []}))
    for s_idx, (rep, sub_m) in enumerate(subgroups):
        gate = early_prefilter.make_core_bypass_record(rep, members=sub_m)
        pf_p = fd / (rep + '.prefilter.json')
        early_prefilter.write(pf_p, gate)
        rel_pf = str(pf_p.relative_to(w))
        proj = {
            'schema': 1,
            'gid': s_idx,
            'representative': rep,
            'tree_available': False,
            'search_only': False,
            'search_evidence_mode': 'round1_rejected',
            'members': list(sub_m),
            'outputs': [{
                'member': rep,
                'source_query': rep,
                'source': pf_p.name,
                'path': rel_pf,
                'sha256': digest(pf_p),
            }],
        }
        atomic(fd / 'member_projections' / ('g%d.json' % s_idx), json.dumps(proj, sort_keys=True) + '\n')
    finish_family(a, state, group, rows, w, dest, staging, False, archive_run)


def family(args, state, gid, group, rows, scan, scratch, staging, orthology=None, plan=None, dest=None, scan_members=None, case_ex=None, case_vog=None):
    dest = dest or state / 'families' / str(gid)
    if (dest / 'outputs.json').is_file():
        return
    core_nids = getattr(args, 'core_nids', None) or frozenset()
    if cs.prefilter_core_bypass_enabled(args) and _is_pure_core_members(group[1], core_nids):
        _bypass_pure_core_scope(
            args, state, gid, group, rows, scratch, staging,
            orthology=orthology, plan=plan, dest=dest,
            is_unit=(dest.parent.name == 'units'),
        )
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    w = scratch / 'family'
    remove(w)
    fd = w / 'filesdir'
    fd.mkdir(parents=True)
    a = scoped(args, w)
    partial_trees = dest.with_name(dest.name + '.partial_trees')
    if partial_trees.is_dir():
        a.partial_trees_dir = str(partial_trees)
    import deferred_flanks
    a.flank_state = state if deferred_flanks.existing_index(state) is not None else None
    a.flank_ids = {n for n in group[1] if len(rows[n])>9 and rows[n][9]=='FLANKING'}
    if a.flank_ids == set(group[1]):
        a.sst = 'mmseqs'
    a.family_group = group
    a.all_bucket_hits = getattr(args, 'representative_round1', False)
    only = getattr(a, 'prefilter_only', False)
    archive_run = only or (a.all_bucket_hits and str(getattr(a, 'prefilter', 'off')).lower() in ('on','1','true','yes'))
    a.first_round_archive = w / 'blastdir' if archive_run else None
    a.savestoragespace = False  # Reclaim after the v6 family checkpoint.
    a.prefilter_workdir = str(state / 'shared')
    a.step = 'all'
    ids = group[1]
    fam_diamond = _family_diamond_queries(a, rows, ids, plan)
    if case_ex and fam_diamond and all(q in case_ex['lookup'] for q in fam_diamond):
        a.case_ex_lookup = case_ex['lookup']
        if not only:
            atomic(w / '.ex_case_batch.json', json.dumps({
                'schema': 1,
                'namespace': os.path.relpath(case_ex['batch_root'], dest),
                'queries': {q: case_ex['lookup'][q][2] for q in fam_diamond},
            }, sort_keys=True) + '\n')
    for nid in ids:
        (fd / nid).symlink_to(state / 'prepared/filesdir' / nid)
    cs.write_qid(a.qid_file, [rows[nid] for nid in ids])
    if orthology is not None:
        a.orthology_subgroups = orthology['groups']
        a.tree_queries = orthology.get('tree_queries', {})
        a.tree_source = orthology.get('tree_source', {})
        if scan_members is None:
            atomic(w / 'query_orthology.json', json.dumps(orthology))
    subgroup_file = w / 'groups/g0/groups.tsv'
    if plan is None:
        cs.step0_group(a)
    else:
        subgroup_file.parent.mkdir(parents=True)
        active_reps = [rep for rep, sub_m in plan if not _is_pure_core_members(sub_m, core_nids)]
        cs.write_members_fasta(
            fd,
            scan_members if scan_members is not None else (active_reps or [rep for rep, _ in plan]),
            w/'groups/g0.fa',
        )
        with subgroup_file.open('w') as selected:
            for idx, (rep, members) in enumerate(plan):
                selected.write('%d\t%s\t%s\n' % (idx, rep, ','.join(members)))
        cs.stamp_qid_reps(a.qid_file, [group], str(w/'groups'), a.clust)
    subgroups_g0 = cs.read_groups_tsv(subgroup_file)[0]
    members = [nid for _, ids, _ in subgroups_g0 for nid in ids]
    if sorted(members) != sorted(ids):
        raise ValueError('Subgroups do not cover every member of family %d' % gid)
    core_bypass_subgroups = (
        {rep: list(sub_m) for rep, sub_m, _ in subgroups_g0 if _is_pure_core_members(sub_m, core_nids)}
        if cs.prefilter_core_bypass_enabled(a) and core_nids
        else {}
    )
    if core_bypass_subgroups and len(core_bypass_subgroups) == len(subgroups_g0):
        _bypass_pure_core_scope(
            args, state, gid, group, rows, scratch, staging,
            orthology=orthology, plan=[(rep, sub_m) for rep, sub_m, _ in subgroups_g0],
            dest=dest, is_unit=(dest.parent.name == 'units'),
        )
        if partial_trees.is_dir():
            remove(partial_trees)
        return
    for name in ('.mmtmp', 'clust_all_seqs.fasta', 'clust_rep_seq.fasta', 'clust_cluster.tsv'):
        remove(w / 'groups/g0' / name)
    if scan.is_file():
        os.replace(scan, w / 'groups/g0/hmmscan.tblout')
    else:
        (w / 'groups/g0/hmmscan.tblout').write_text('')
    vog_scan_src = scan.parent / ('%d.vog' % gid)
    a.domain_representatives = scan_members is not None
    pool_args = copy.copy(a)
    pool_args.th = a.th * a.pj
    pool_args.pj = 1
    pool_args.pool_cache_dir = getattr(args, 'pool_cache_dir', None)
    if core_bypass_subgroups:
        pool_args.core_bypass_reps = set(core_bypass_subgroups)
        pool_args.core_bypass_members = core_bypass_subgroups
    if scan_members is None and vog_scan_src.is_file():
        os.replace(vog_scan_src, w / 'groups/g0/vogscan.tblout')
        pool_args.skip_vogscan = True
    cs.build_source_group(pool_args, [group], str(w / 'groups'), 0, batch_ok=True)
    if scan_members is not None:
        atomic(w/'profile_search.json', json.dumps({'method':'hmmscan', 'queries':scan_members}))
    remove(w / 'groups/g0/hmmscan.tblout')
    remove(w / 'groups/g0/vogscan.tblout')
    remove(w / 'groups/g0.fa')
    cs.merge_step1(a, strict=True)
    flank_group = any(len(rows[n]) > 9 and rows[n][9] == 'FLANKING' for n in ids)
    if only or flank_group or str(getattr(a, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes'):
        import round1_pool
        pool_args.round1_jobs = a.pj
        pool_args.search_threads = a.th
        if case_vog is not None:
            pool_args.case_vog_lookup = case_vog
        pool_args.case_main_lookup = getattr(args, 'case_main_lookup', None)
        pool_args.case_merged_main_lookup = getattr(args, 'case_merged_main_lookup', None)
        round1_pool.prepare(pool_args, [group], [0], str(w / '.round1'))
        if not only:
            for rep, _, _ in cs.read_groups_tsv(a.groups_tsv)[0]:
                cs._round2_input(str(w / 'groups/g0'), 0, rep)
        remove(w / '.round1')
    if not only:
        cs.step2_buildtree(a)
    finish_family(a, state, group, rows, w, dest, staging, only, archive_run)
    if partial_trees.is_dir():
        remove(partial_trees)


def finish_family(a, state, group, rows, w, dest, staging, only, archive_run):
    fd = w/'filesdir'
    groups, _ = cs.read_groups_tsv(a.groups_tsv)
    projects = []
    for i, (rep, members, _) in enumerate(groups):
        if any(s and s in rep for s in getattr(a, 'skip_species', [])):
            continue
        if only:
            if not (a.first_round_archive / (rep + '.json')).is_file():
                raise ValueError('Missing benchmark evidence: ' + rep)
            continue
        rec = load(fd / 'member_projections' / ('g%d.json' % i))
        if rec['representative'] != rep or not rec['outputs']:
            raise ValueError('Missing projection for ' + rep)
        for item in rec['outputs']:
            if digest(w / item['path']) != item['sha256']:
                raise ValueError('Incomplete projection: ' + item['path'])
        projects.extend(item['path'] for item in rec['outputs'])
    for path in fd.glob('*.prefilter.json'):
        relative = str(path.relative_to(w))
        if relative not in projects:
            projects.append(relative)
    # Preserve the primary lookup separately. It takes precedence over
    # short2long additions when merging different families in source order.
    primary = w / 'groups/g0/Database_sequences_id.txt'
    is_unit = (dest.parent.name == 'units')
    if is_unit and not only and (primary.is_file() or (w / 'Database_sequences_id.txt').is_file()):
        import family_id_store
        family_id_store.publish_unit_id_tables(
            dest.parent.parent, w, primary, w / 'Database_sequences_id.txt'
        )
    elif primary.is_file():
        real_prim = Path(os.path.realpath(primary))
        try:
            os.link(real_prim, w / 'primary.tsv')
        except OSError:
            shutil.copy2(real_prim, w / 'primary.tsv')
    atomic(w / 'outputs.json', json.dumps({'outputs': projects, 'subgroups': len(groups)}))
    # Strip only disposable artifacts before publishing. The shared filesystem
    # never receives a node-local HOG pool, even temporarily during transfer.
    for path in [w / 'groups/g0', w / '.round1', *w.glob('bt_[0-9]*'), w / '.cleanup',
                 w / '.progress', w / '.merged.step1']:
        remove(path)
    if only:
        remove(w/'.round1_ex_batches')
    if archive_run:
        import prefilter_archive
        prefilter_archive.write_members(a.first_round_archive, groups, group[0], rows, a, fd)
        route = state.parent / 'blastdir/prefilter' / dest.relative_to(state/'families')
        route.parent.mkdir(parents=True, exist_ok=True)
        # An interrupted attempt can leave a published archive without a family
        # receipt. Only the family owner writes here; replace its recorded files.
        if route.exists():
            if route.is_symlink() or not (route/'members.tsv.gz').is_file():
                raise ValueError('Unexpected archive destination: '+str(route))
            remove(route)
        try:
            os.rename(a.first_round_archive, route)
        except OSError as exc:
            if exc.errno != errno.EXDEV:
                raise
            temp = route.with_name(route.name+'.publishing')
            remove(temp)
            shutil.copytree(a.first_round_archive, temp)
            os.rename(temp, route)
            remove(a.first_round_archive)
        # This link must resolve *after* moving the family out of its storage slot.
        a.first_round_archive.symlink_to(os.path.relpath(route, dest), target_is_directory=True)
    try:
        os.rename(w, dest)
    except OSError as exc:
        if exc.errno != errno.EXDEV:
            raise
        _copytree_preserve_hardlinks(w, staging)
        os.rename(staging, dest)
        remove(w)


_BH_MOD_CACHE = None


def _get_buildhog_mod():
    global _BH_MOD_CACHE
    if _BH_MOD_CACHE is None:
        from importlib.machinery import SourceFileLoader
        _BH_MOD_CACHE = SourceFileLoader('_bh_flow_helper', cs.block('buildhog')).load_module()
    return _BH_MOD_CACHE


def _parse_pf_pool_tbl(tbl_path, reps=None, ga_table=None):
    if not tbl_path.is_file() or tbl_path.stat().st_size == 0:
        return ()
    bh_mod = _get_buildhog_mod()
    return tuple(bh_mod.parse_pf_pool(str(tbl_path), set(reps) if reps is not None else None, ga_table, quiet=True))


def _strip_hog_level(hog):
    if hog.startswith('__nohog__'):
        return ''
    return hog.rsplit('.', 1)[0] if '.' in hog else hog


def typed_family(args, state, gid, group, rows, scan, scratch, staging, record, plan, case_ex=None, case_vog=None):
    """Commit each ortho subgroup with family-level pool caching, batch MAIN search, and cooperative unit locks."""
    parent = state/'families'/str(gid)
    if (parent/'outputs.json').is_file():
        return
    units = record['orthology_groups']
    units_dir = parent / 'units'
    units_dir.mkdir(parents=True, exist_ok=True)
    pending_indices = [i for i in range(len(units)) if not (units_dir / str(i) / 'outputs.json').is_file()]
    if not pending_indices:
        with locked(parent / 'finalize_units.lock'):
            if not (parent / 'outputs.json').is_file():
                atomic(parent/'query_orthology.json', json.dumps(record))
                atomic(parent/'outputs.json', json.dumps({'unit_count': len(units), 'subgroups': len(plan)}))
        return
    pending_set = set(pending_indices)
    group_index = {nid: i for i, members in enumerate(units) for nid in members}
    unit_plans = [[] for _ in units]
    for rep, members in plan:
        index = group_index[rep]
        if any(group_index[n] != index for n in members):
            raise ValueError('Representative group spans orthology units')
        unit_plans[index].append((rep, members))
    # hmmscan emits all hits for a query consecutively; split only for pending units.
    lean = getattr(args, 'lean_scratch', False) and getattr(args, 'sst', None) == 'mmseqs'
    progress = getattr(args, '_progress7', None)
    if lean:
        spans = wp.scan_index(scan, group_index, pending_set)
    elif scan.is_file():
        with scan.open() as src, ExitStack() as files:
            current = None
            stream = None
            for line in src:
                if not line.strip() or line.startswith('#'):
                    continue
                index = group_index.get(line.split(None, 3)[2])
                if index is None or index not in pending_set:
                    current = None
                    stream = None
                    continue
                if index != current:
                    files.close()
                    stream = files.enter_context((scratch/('ortho-%d.tbl' % index)).open('a'))
                    current = index
                stream.write(line)

    u_args = copy.copy(args)
    pool_cache_dir = scratch / 'typed_pool_cache'
    u_args.pool_cache_dir = str(pool_cache_dir)
    merged_main_lookup = {}
    is_uw = bool(getattr(args, 'unit_worker', False)
                 or os.environ.get('HGTSTART_UNIT_WORKER', '').lower() in ('1', 'true', 'yes'))

    # Goldmine 1+2: Pre-build shared pool once & batch-search MAIN merged DB across units sharing pf_pool
    engine = (getattr(args, 'sst', None) or 'diamond').lower()
    if engine == 'auto':
        engine = 'diamond'
    hog_arg = '__nohog__' if group[0].startswith('__nohog__') else group[0]
    hog_key = _strip_hog_level(group[0])
    if engine == 'diamond' and len(pending_indices) >= 2 and not is_uw:
        pfam_ga_p = str(Path(args.db) / 'idx/pfam_ga.tsv')
        by_pf = {}
        core_nids = getattr(args, 'core_nids', None) or frozenset()
        for i in pending_indices:
            if cs.prefilter_core_bypass_enabled(args) and _is_pure_core_members(units[i], core_nids):
                continue
            d_reps = record['domain_queries'][units[i][0]]
            pf_t = _parse_pf_pool_tbl(scratch / ('ortho-%d.tbl' % i), reps=d_reps, ga_table=pfam_ga_p)
            by_pf.setdefault(pf_t, []).append(i)
        bt_mod = None
        main_batch_root = scratch / 'typed_main_batch'
        for pf_t, idx_list in by_pf.items():
            if len(idx_list) < 2 or not (pf_t or hog_key):
                continue
            b_queries = []
            seen_bq = set()
            for idx in idx_list:
                for q in _family_diamond_queries(u_args, rows, units[idx], unit_plans[idx]):
                    if q not in seen_bq:
                        seen_bq.add(q)
                        b_queries.append(q)
            if len(b_queries) < 2:
                continue
            exact_sig = hashlib.sha256(json.dumps([
                os.path.realpath(args.db), 'diamond', hog_key, list(pf_t),
            ]).encode()).hexdigest()[:24]
            exact_dir = pool_cache_dir / 'exact' / exact_sig
            if not (exact_dir / 'READY').is_file():
                i0 = idx_list[0]
                pre_dir = scratch / '_pool_prebuild'
                remove(pre_dir)
                (pre_dir / 'g0').mkdir(parents=True, exist_ok=True)
                t0 = scratch / ('ortho-%d.tbl' % i0)
                t0.touch()
                shutil.copy2(t0, pre_dir / 'g0/hmmscan.tblout')
                d_qs = record['domain_queries'][units[i0][0]]
                cs.write_members_fasta(state / 'prepared/filesdir', d_qs, pre_dir / 'g0.fa')
                with (pre_dir / 'g0/groups.tsv').open('w') as gf:
                    for s_i, (rep, m_ids) in enumerate(unit_plans[i0]):
                        gf.write('%d\t%s\t%s\n' % (s_i, rep, ','.join(m_ids)))
                pre_args = copy.copy(u_args)
                pre_args.th = args.th * args.pj
                pre_args.pj = 1
                pre_args.domain_representatives = True
                cs.build_source_group(pre_args, [(hog_arg, units[i0])], str(pre_dir), 0, batch_ok=True)
                remove(pre_dir)
            if (exact_dir / 'subdb/merged_subdb.json').is_file() and (exact_dir / 'search_db.faa.dmnd').is_file():
                if bt_mod is None:
                    from importlib.machinery import SourceFileLoader
                    bt_mod = SourceFileLoader('_bt_typed_main', cs.block('buildtree')).load_module()
                sig_dir = main_batch_root / exact_sig
                sig_dir.mkdir(parents=True, exist_ok=True)
                eff_th = max(1, int(args.th * args.pj))
                ev = float(getattr(args, 'evalue', 1e-5))
                print('[step1] family %d batch MAIN search: %d unit queries vs shared pool %s'
                      % (gid, len(b_queries), exact_sig[:8]), flush=True)
                for b_start in range(0, len(b_queries), 1024):
                    chunk_q = b_queries[b_start:b_start + 1024]
                    q_faa = sig_dir / ('q_%d.faa' % b_start)
                    raw_out = sig_dir / ('raw_%d.tsv' % b_start)
                    tok_to_q = {}
                    with q_faa.open('w') as qout:
                        for q in chunk_q:
                            with (state / 'prepared/filesdir' / q).open() as sfp:
                                hdr = sfp.readline().strip()
                                seq = ''.join(ln.strip() for ln in sfp if not ln.startswith('>'))
                            tok = hdr[1:].split()[0] if hdr.startswith('>') and hdr[1:].split() else q
                            tok_to_q[tok] = q
                            qout.write('>%s\n%s\n' % (tok, seq))
                    bt_mod.run_diamond_merged_subdb(str(q_faa), str(exact_dir / 'search_db.faa.dmnd'),
                                                    str(raw_out), eff_th, ev)
                    per_q = {q: [] for q in chunk_q}
                    if raw_out.is_file():
                        with raw_out.open() as rfh:
                            for ln in rfh:
                                if ln.strip():
                                    qname = tok_to_q.get(ln.split('\t', 1)[0])
                                    if qname is not None:
                                        per_q[qname].append(ln)
                        raw_out.unlink()
                    q_faa.unlink(missing_ok=True)
                    for q in chunk_q:
                        q_tsv = sig_dir / (q + '.tsv')
                        q_tsv.write_text(''.join(per_q[q]))
                        merged_main_lookup[q] = (str(q_tsv), str(exact_dir / 'subdb'))
    if merged_main_lookup:
        u_args.case_merged_main_lookup = merged_main_lookup

    # Offset cooperative unit workers so parallel workers immediately spread across disjoint units
    ordered_pending = list(pending_indices)
    if is_uw and len(ordered_pending) > 1:
        rot = (os.getpid() * 131) % len(ordered_pending)
        ordered_pending = ordered_pending[rot:] + ordered_pending[:rot]

    remaining = len(pending_indices)
    if progress:
        progress.update(force=True, phase='units', family=gid, units=len(units), available=remaining)
    try:
        for i, claimed in wp.claims(units_dir, ordered_pending, is_uw):
            table = scratch / ('ortho-%d.tbl' % i)
            if claimed:
                members = units[i]
                if lean:
                    wp.materialize(scan, table, spans.get(i))
                else:
                    table.touch()
                family(u_args, state, gid, (group[0], members), rows, table, scratch, staging,
                       record, unit_plans[i], units_dir / str(i), record['domain_queries'][members[0]],
                       case_ex=case_ex, case_vog=case_vog)
                if lean:
                    remove(pool_cache_dir)
            table.unlink(missing_ok=True)
            remaining -= 1
            if progress:
                progress.update(available=remaining, force=remaining == 0)
    finally:
        remove(pool_cache_dir)
        remove(scratch / 'typed_main_batch')
        if scan.parent == scratch / 'scan':
            scan.unlink(missing_ok=True)

    if all((units_dir / str(k) / 'outputs.json').is_file() for k in range(len(units))):
        with locked(parent / 'finalize_units.lock'):
            if not (parent / 'outputs.json').is_file():
                atomic(parent/'query_orthology.json', json.dumps(record))
                atomic(parent/'outputs.json', json.dumps({'unit_count': len(units), 'subgroups': len(plan)}))


def family_scopes(state, families):
    for gid in range(len(families)):
        parent = state/'families'/str(gid)
        count = load(parent/'outputs.json').get('unit_count')
        if count is None:
            yield gid, parent
        else:
            for i in range(count):
                yield gid, parent/'units'/str(i)


def _family_scope_pairs(state, families, threads=1):
    workers = min(max(1, int(threads or 1)), 16)
    if len(families) < 64 or workers <= 1:
        return list(family_scopes(state, families))
    from concurrent.futures import ThreadPoolExecutor

    def _read_unit_count(gid):
        parent = state / 'families' / str(gid)
        return gid, parent, load(parent / 'outputs.json').get('unit_count')

    pairs = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for start in range(0, len(families), 512):
            batch = range(start, min(start + 512, len(families)))
            for gid, parent, count in pool.map(_read_unit_count, batch):
                if count is None:
                    pairs.append((gid, parent))
                else:
                    for i in range(count):
                        pairs.append((gid, parent / 'units' / str(i)))
    return pairs


def merge_database_ids(
    scopes,
    destination,
    treedir=None,
    dbpath=None,
    qid_file=None,
    rewrite_trees=True,
    threads=1,
    filesdir=None,
    receipt_dir=None,
):
    """Preserve v5 source-family precedence, sorted supplemental IDs, and bare-ID backfill across trees + BLAST evidence."""
    from ordered_id_merge import reduce_ids
    scopes = [str(s) for s in scopes]
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    workers = min(max(1, int(threads or 1)), 16)
    fd, tmp_name = tempfile.mkstemp(prefix='.' + destination.name + '.', dir=str(destination.parent))
    try:
        with os.fdopen(fd, 'w', buffering=1024 * 1024, encoding='utf-8') as out:
            reduce_ids(scopes, out, workers)
        os.replace(tmp_name, destination)
    finally:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
    if (treedir is not None or filesdir is not None) and dbpath:
        from tree_labels import backfill_bare_tree_leaves, write_bare_backfill_receipt
        stats = backfill_bare_tree_leaves(
            treedir, destination, dbpath,
            qid_path=qid_file, rewrite_trees=rewrite_trees, threads=threads,
            filesdir=filesdir,
        )
        if receipt_dir is not None:
            write_bare_backfill_receipt(receipt_dir, stats, source='family_flow_prepare')
        if stats['bare_nids_backfilled'] or stats['trees_updated']:
            print('[step2] backfilled %d bare n_\\d+@@taxid database IDs across %d/%d Step 1 trees and %d BLAST evidence files'
                  % (stats['bare_nids_backfilled'], stats['trees_updated'], stats['trees_scanned'], stats.get('blast_files_scanned', 0)), flush=True)
        return stats
    return None


def link_or_copy(source, target):
    try:
        os.link(source, target)
    except OSError as exc:
        if exc.errno not in (errno.EXDEV, errno.EPERM, errno.EACCES):
            raise
        try:
            os.symlink(os.path.abspath(source), target)
        except FileExistsError:
            pass


def replace_with_relative_link(path, target):
    try:
        tmp = path.with_name(path.name + '.publishing')
        tmp.unlink(missing_ok=True)
        tmp.symlink_to(os.path.relpath(target, path.parent))
        os.replace(tmp, path)
    except PermissionError:
        return


def restore_merged_checkpoints(state, dest):
    """Detach published checkpoints before replacing an interrupted global result."""
    if dest.is_dir():
        from itertools import chain
        families = state/'families'
        dest_resolved = dest.resolve()
        for path in chain(families.glob('*/filesdir/*_2refseq_merged'),
                          families.glob('*/units/*/filesdir/*_2refseq_merged')):
            if path.is_symlink():
                try:
                    source = path.resolve(strict=True)
                except FileNotFoundError:
                    # Zero-copy overlay: a legacy/foreign checkpoint may point at a
                    # previous global workspace that is no longer present.  It is
                    # not managed by this dest; leave it untouched.
                    continue
                if not source.is_relative_to(dest_resolved) or source.parent.name != 'blastdir' or source.name != path.name:
                    # Same zero-copy case: symlink belongs to another (source)
                    # workdir.  It is not this dest's published checkpoint.
                    continue
                tmp = path.with_name(path.name + '.restoring')
                tmp.unlink(missing_ok=True)
                link_or_copy(source, tmp)
                os.replace(tmp, path)


def publish_merged_evidence(dest, outputs, workers=None):
    pending = []
    for checkpoint, public in outputs:
        archive = dest / '_run' / checkpoint.name
        public.parent.mkdir(exist_ok=True)
        if archive.is_symlink() and public.is_file() and archive.resolve() == public.resolve():
            continue
        if archive.is_file() and not archive.is_symlink():
            archive.rename(public)
            replace_with_relative_link(archive, public)
        elif archive.is_symlink() and archive.is_file():
            shutil.copy2(archive.resolve(), public)
            replace_with_relative_link(archive, public)
        elif public.is_file() and not public.is_symlink():
            continue
        elif public.is_symlink() and public.is_file():
            real_src = public.resolve()
            public.unlink()
            shutil.copy2(real_src, public)
        elif (dest / '.finalized').is_file():
            if checkpoint.is_file() and not public.is_file():
                link_or_copy(checkpoint, public)
            elif not checkpoint.is_file():
                continue
        elif checkpoint.is_file():
            shutil.copy2(checkpoint.resolve(), public)
            if not archive.exists():
                replace_with_relative_link(archive, public)
        else:
            continue
        pending.append((checkpoint, public))
    if not pending:
        return
    io_workers = cs.storage_cleanup._io_workers(workers)
    public_paths = [str(public) for _, public in pending]
    proof_map = cs.storage_cleanup.proof_many(str(dest), public_paths, workers=io_workers, ignore_errors=False)
    moves = []
    for checkpoint, public in pending:
        pub_str = str(public)
        moves.append(('filesdir/' + checkpoint.name, proof_map[pub_str], pub_str))
        replace_with_relative_link(checkpoint, public)
    cs.storage_cleanup.record_collation(str(dest), moves, workers=io_workers)


def _staged_merged_evidence_path(sp_stem, nid):
    staging = os.environ.get('HGTSTART_BLASTDIR_STAGING')
    if not staging:
        return None
    p = Path(staging) / (str(sp_stem) + '_dir') / 'blastdir' / (str(nid) + '_2refseq_merged')
    return p if p.is_file() else None


def _populate_filesdir_symlinks(src, dst):
    """Zero-copy symlink farm for prepared/filesdir (many tiny files)."""
    if not src.exists():
        return
    dst.mkdir(parents=True, exist_ok=True)
    with os.scandir(src) as it:
        for entry in it:
            target = dst / entry.name
            try:
                target.symlink_to(entry.path)
            except FileExistsError:
                pass


def _prepare_global_dest(args, state, data, dest):
    # Retry global analysis from the intact family checkpoints in a private folder.
    restore_merged_checkpoints(state, dest)
    remove(dest)
    prepared = state / 'prepared'
    if 'flank_screen_sha256' in data:
        from flank_swissprot import SCREEN
        if digest(prepared / SCREEN) != data['flank_screen_sha256']:
            raise ValueError('Step 0 flank evidence changed')
    shutil.copytree(prepared, dest, symlinks=True,
                    ignore=lambda folder, names: {'coregene'} if Path(folder) == prepared else set())
    # Replace the copied prepared/filesdir symlink with a real writable directory
    # containing symlinks back to the read-only Step-1 prepared files.  Step2
    # must be able to add <nid>_2refseq_merged evidence inside dest/filesdir.
    filesdir_src = prepared / 'filesdir'
    filesdir_dst = dest / 'filesdir'
    if filesdir_dst.is_symlink() or not filesdir_dst.is_dir():
        remove(filesdir_dst)
        filesdir_dst.mkdir(parents=True, exist_ok=True)
    _populate_filesdir_symlinks(filesdir_src, filesdir_dst)
    upgraded_flank_screen = False
    if (dest / 'flank_swissprot_screen.json').is_file():
        from flank_swissprot import POLICY, SCREEN, ensure_compatible_screen_file
        upgraded_flank_screen, old_pol, _ = ensure_compatible_screen_file(
            dest / SCREEN,
            default_level=getattr(args, 'taxonresolution', 3),
        )
        if upgraded_flank_screen:
            print('[step2] upgraded legacy Step 0 flank screen policy (%s -> %s) in working copy; Frontier enabled'
                  % (old_pol, POLICY), flush=True)
    bank = state/'shared/flank-majority'
    if bank.is_dir() and not upgraded_flank_screen:
        from flank_swissprot import SCREEN
        evidence = load(dest / SCREEN)
        for receipt_p in bank.glob('*.json'):
            if receipt_p.stem in evidence.get('calls', {}) and isinstance(evidence['calls'][receipt_p.stem], dict):
                entry = evidence['calls'][receipt_p.stem]
                entry['thin'] = load(receipt_p)
                entry['thin_vote'] = load(receipt_p.with_suffix('.votes'))
        atomic(dest / SCREEN, json.dumps(evidence))
    if not (dest / 'flank_swissprot_screen.json').is_file() and data['config']['mode'] in ('singleseq', 'multiseqs', 'singlegenome', 'multigenomes') and 'flank_screen_sha256' not in data:
        from flank_swissprot import SCREEN, POLICY
        atomic(dest / SCREEN, json.dumps(dict(policy=POLICY, level=args.taxonresolution, calls={})))
    for directory, target in [(prepared / 'coregene', 'coregene'), (state / 'shared/prefilter', 'prefilter')]:
        if directory.is_dir():
            (dest / target).symlink_to(directory, target_is_directory=True)
    a = scoped(args, dest)
    rows = cs.read_qid(a.qid_file)
    qid = {r[0]: r for r in rows}
    multi = data['config']['mode'].startswith('multi')
    nid_stem_map = cs.qid_nid_species_map(rows, fls=getattr(a, 'fls', None)) if multi else {}
    if multi:
        resolved_stems = cs.species_stems(a) if getattr(a, 'fls', None) else list(dict.fromkeys(nid_stem_map.values()))
        stem_set = set(resolved_stems)
        raw_stems = {Path(f).stem for f in (getattr(a, 'fls', None) or [])} | {
            Path(r[3]).stem for r in rows if len(r) >= 4 and r[3] and r[3] not in ('NA', 'N/A')
        }
        for rs in raw_stems:
            if rs and rs not in stem_set:
                stale_dir = dest / (rs + '_dir')
                if stale_dir.is_dir() and not stale_dir.is_symlink():
                    remove(stale_dir)
        for si, stem in enumerate(resolved_stems):
            sp_core_dst = dest / (stem + '_dir') / 'COREids.txt'
            if not (sp_core_dst.is_file() and sp_core_dst.stat().st_size > 0):
                idx_core = prepared / 'coregene' / ('species_%02d' % si) / 'core_ids.txt'
                if idx_core.is_file() and idx_core.stat().st_size > 0:
                    sp_core_dst.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(idx_core, sp_core_dst)
    merged = []
    seen_paths = set()
    scopes = []
    (dest / 'groups').mkdir(exist_ok=True)
    (dest / 'treedir').mkdir(exist_ok=True)
    workers = min(max(1, int((getattr(args, 'th', 1) or 1) * (getattr(args, 'pj', 1) or 1))), 16)
    scope_pairs = _family_scope_pairs(state, data['families'], threads=workers)

    def _read_scope_bundle(gid_and_w):
        gid, w = gid_and_w
        return (
            gid, w,
            cs.read_qid(w / 'Query_sequences_id.txt'),
            load(w / 'outputs.json')['outputs'],
            cs.read_groups_tsv(w / 'groups/groups.tsv')[0],
        )

    def _exec_file_op(op):
        is_link, src, dst = op
        if is_link:
            link_or_copy(src, dst)
        else:
            shutil.copy2(src, dst)

    with open(a.groups_tsv, 'w') as route:
        idx = 0
        if len(scope_pairs) >= 64 and workers > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for start in range(0, len(scope_pairs), 256):
                    chunk = scope_pairs[start:start + 256]
                    file_ops = []
                    for gid, w, qid_rows_local, outputs_local, group_rows_local in pool.map(_read_scope_bundle, chunk):
                        scopes.append(str(w))
                        for r in qid_rows_local:
                            qid[r[0]] = r
                        for rel in outputs_local:
                            if rel in seen_paths:
                                continue
                            seen_paths.add(rel)
                            if rel.endswith('_2refseq_merged'):
                                nid = Path(rel).name.removesuffix('_2refseq_merged')
                                sp_stem = nid_stem_map.get(nid) or cs.resolve_fl_path_stem(qid[nid][3], getattr(a, 'fls', None))
                                result_dir = dest / (sp_stem + '_dir') if multi else dest
                                public = result_dir / 'blastdir' / Path(rel).name
                                staged = _staged_merged_evidence_path(sp_stem, nid)
                                checkpoint = staged if staged is not None else (w / rel)
                                merged.append((checkpoint, public))
                                file_ops.append((True, checkpoint, dest / rel))
                            else:
                                file_ops.append((False, w / rel, dest / rel))
                        for rep, ids, _ in group_rows_local:
                            route.write('%d\t%s\t%s\t%d\n' % (idx, rep, ','.join(ids), gid))
                            idx += 1
                    for parent_d in {op[2].parent for op in file_ops}:
                        parent_d.mkdir(parents=True, exist_ok=True)
                    list(pool.map(_exec_file_op, file_ops))
        else:
            for gid, w in scope_pairs:
                scopes.append(str(w))
                for r in cs.read_qid(w / 'Query_sequences_id.txt'):
                    qid[r[0]] = r
                for rel in load(w / 'outputs.json')['outputs']:
                    if rel in seen_paths:
                        continue
                    seen_paths.add(rel)
                    if rel.endswith('_2refseq_merged'):
                        nid = Path(rel).name.removesuffix('_2refseq_merged')
                        sp_stem = nid_stem_map.get(nid) or cs.resolve_fl_path_stem(qid[nid][3], getattr(a, 'fls', None))
                        result_dir = dest / (sp_stem + '_dir') if multi else dest
                        public = result_dir / 'blastdir' / Path(rel).name
                        staged = _staged_merged_evidence_path(sp_stem, nid)
                        checkpoint = staged if staged is not None else (w / rel)
                        merged.append((checkpoint, public))
                        link_or_copy(checkpoint, dest / rel)
                    else:
                        shutil.copy2(w / rel, dest / rel)
                for rep, ids, _ in cs.read_groups_tsv(w / 'groups/groups.tsv')[0]:
                    route.write('%d\t%s\t%s\t%d\n' % (idx, rep, ','.join(ids), gid))
                    idx += 1
    cs.write_qid(a.qid_file, [qid[r[0]] for r in rows])
    atomic(dest / '.family_scopes.json', json.dumps(scopes))
    merge_database_ids(scopes, dest / 'Database_sequences_id.txt',
                       treedir=dest / 'treedir', dbpath=args.db, qid_file=a.qid_file,
                       threads=workers, filesdir=dest / 'filesdir', receipt_dir=dest)
    a.target_resolved = rows[0][0] if rows else ''
    if multi:
        a.hid_species = cs.qid_rows_hid_species(rows, fls=getattr(a, 'fls', None))
    if data['config']['mode'] in ('singleseq', 'multiseqs'):
        cs.validate_step0_flank_n(a, target_mode=bool(a.target or a.singleseq_mode))
    gate_files = sorted((dest / 'filesdir').glob('*.prefilter.json'))
    if gate_files:
        import early_prefilter
        if len(gate_files) >= 64 and workers > 1:
            from concurrent.futures import ThreadPoolExecutor
            loaded_gates = []
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for start in range(0, len(gate_files), 2048):
                    loaded_gates.extend(pool.map(load, gate_files[start:start + 2048]))
            pf_summary = early_prefilter.report(
                (g for g in loaded_gates), dest / 'prefilter', 'shared',
                summary_path=dest / 'prefilter/prefilter_summary.json',
            )
        else:
            pf_summary = early_prefilter.report(
                (load(p) for p in gate_files), dest / 'prefilter', 'shared',
                summary_path=dest / 'prefilter/prefilter_summary.json',
            )
        early_prefilter.write(dest / 'prefilter/shared.HGT_prefilter_summary.json', pf_summary)
        atomic(state.parent / 'prefilter_summary.json', json.dumps(pf_summary, indent=2, sort_keys=True) + '\n')
    return a, rows, qid, multi, merged


def step2_stage_receipt(root, name):
    return Path(root) / '.progress/step2' / str(name)


def _species_count(args, data):
    if not data['config']['mode'].startswith('multi'):
        return 1
    if getattr(args, 'fls', None):
        return max(1, len(args.fls))
    raw_fl = data['config'].get('parameters', {}).get('fl', '')
    return max(1, len([x for x in str(raw_fl).split(',') if x.strip()]))


def _publish_result_and_species_links(root, dest, result, multi, args):
    if not result.exists():
        result.symlink_to(os.path.relpath(dest, result.parent), target_is_directory=True)
    if multi and getattr(args, 'fls', None):
        for stem in cs.species_stems(args):
            sp_target = result / (stem + '_dir')
            if not sp_target.is_dir():
                continue
            sp_link = Path(root) / (stem + '_dir')
            if sp_link.exists() and not sp_link.is_symlink():
                continue
            replace_with_relative_link(sp_link, sp_target)


def _annotate_and_distribute_global_dest(args, state, data, dest, a, qid, multi, merged, case_n=0):
    marker = dest / '.global_annotated.json'
    if marker.is_file() and not getattr(args, 'force', False):
        if multi:
            cs.distribute_results(a)
        return
    if case_n and int(case_n) > 0:
        a.step = '4'
        a.case = int(case_n)
        a.case_id = 0
        cs.merge_step3(a)
        a.case = 0
    if multi:
        cs.distribute_results(a)
    cs.step4_collate(a)
    publish_merged_evidence(dest, merged)
    archives = state.parent / 'blastdir/prefilter'
    if archives.is_dir():
        public = dest / 'blastdir/prefilter'
        public.parent.mkdir(exist_ok=True)
        if not public.exists():
            public.symlink_to(os.path.relpath(archives, public.parent), target_is_directory=True)
    if 'query_orthology' in data:
        import query_orthology
        query_orthology.publish(state, data, dest, qid)
    atomic(marker, json.dumps({'status': 'DONE', 'case_n': int(case_n or 0)}))


def _run_one_species_postprocess(sp):
    import clean_deliverables
    clean_deliverables.ensure_raw_inputs_for_postprocess(sp)
    cs.step4_codonusage(sp)
    cs.step4_compare(sp)
    cs.step4_intron(sp)
    cs.step5_visualization(sp)


def _run_species_postprocess_batch(args, root, state, a, multi, track_receipts=False):
    if not multi:
        _run_one_species_postprocess(a)
        return
    stems = cs.species_stems(a)
    species_list = [(i + 1, stem, cs.per_species_args(a, i, stem)) for i, stem in enumerate(stems)]
    force = getattr(args, 'force', False)
    pending = [
        (idx, stem, sp)
        for idx, stem, sp in species_list
        if force or not track_receipts or not done(step2_stage_receipt(root, 'species%d' % idx))
    ]
    if not pending:
        return
    total_threads = max(1, int((getattr(args, 'th', 1) or 1) * (getattr(args, 'pj', 1) or 1)))
    max_workers = 1
    if len(pending) > 1 and total_threads > 1:
        max_workers = min(
            len(pending),
            max(2, total_threads // 4) if total_threads >= 8 else total_threads,
        )
    worker_th = max(1, total_threads // max_workers)

    def _run_item(item):
        idx, stem, sp = item
        sp_copy = copy.copy(sp)
        if max_workers > 1:
            sp_copy.th = worker_th
            sp_copy.pj = 1
        if track_receipts:
            with locked(state / ('step2_species%d.lock' % idx)):
                if not force and done(step2_stage_receipt(root, 'species%d' % idx)):
                    return
                rec_p = step2_stage_receipt(root, 'species%d' % idx)
                atomic(rec_p, 'RUNNING\n')
                try:
                    _run_one_species_postprocess(sp_copy)
                    atomic(state / 'species_postprocess' / ('species%d.json' % idx),
                           json.dumps({'species_index': idx, 'stem': stem, 'status': 'DONE'}))
                    atomic(rec_p, 'DONE\n')
                except BaseException:
                    atomic(rec_p, 'FAILED\n')
                    raise
        else:
            _run_one_species_postprocess(sp_copy)

    if max_workers > 1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            for fut in [pool.submit(_run_item, it) for it in pending]:
                fut.result()
    else:
        for it in pending:
            _run_item(it)


def _finalize_global_dest(args, state, data, dest, a, qid, multi, merged, case_n=0, track_species_receipts=False):
    _annotate_and_distribute_global_dest(args, state, data, dest, a, qid, multi, merged, case_n=case_n)
    _run_species_postprocess_batch(args, state.parent, state, a, multi, track_receipts=track_species_receipts)


def assemble(args, state, data, dest):
    a, _rows, qid, multi, merged = _prepare_global_dest(args, state, data, dest)
    cs.step3_inferhgt(a)
    _finalize_global_dest(args, state, data, dest, a, qid, multi, merged, case_n=0, track_species_receipts=False)


def _write_step2_commands(args, mode, root, s2_case_n):
    prefix = 'cd ' + shlex.quote(os.getcwd()) + ' && '
    params = [str(Path(cs.BASE_DIR) / 'hgtstart')]
    if not getattr(args, 'trees_from_off', None):
        params.extend(['-mode', mode])
    params += selectors(sys.argv[1:])
    cmd = prefix + ' '.join(map(shlex.quote, params + ['--workdir', args.workdir, '--step', '2', '--case', str(s2_case_n)]))
    folder = root / 'case_commands'
    folder.mkdir(exist_ok=True)
    shard_lines = [cmd + ' --case-id %d' % i for i in range(1, s2_case_n + 1)]
    atomic(folder / 'step2.shards.sh', '#!/bin/sh\n# One command per Step 2 shard worker.\nset -e\n' + '\n'.join(shard_lines) + '\n')
    atomic(folder / 'step2.merge.sh', '#!/bin/sh\nset -e\n' + cmd + ' --step2-part merge\n')
    if mode.startswith('multi') and getattr(args, 'fls', None):
        sp_n = len(cs.species_stems(args))
        flank_lines = [cmd + ' --step2-part flank:%d' % i for i in range(1, sp_n + 1)]
        species_lines = [cmd + ' --step2-part species:%d' % i for i in range(1, sp_n + 1)]
        atomic(folder / 'step2.flank.sh',
               '#!/bin/sh\n# Optional: one command per species flank pre-screening worker (1..%d).\nset -e\n' % sp_n
               + '\n'.join(flank_lines) + '\n')
        atomic(folder / 'step2.annotate.sh',
               '#!/bin/sh\n# Global candidate collation, annotation, EX-family enrichment & per-species HGT_final_info.txt distribution.\nset -e\n'
               + cmd + ' --step2-part annotate\n')
        atomic(folder / 'step2.species.sh',
               '#!/bin/sh\n# One command per species <stem>_dir post-processing worker (1..%d).\nset -e\n' % sp_n
               + '\n'.join(species_lines) + '\n')
        atomic(folder / 'step2.finalize.sh',
               '#!/bin/sh\n# Verify all species workers and publish final results/ + <stem>_dir links.\nset -e\n'
               + cmd + ' --step2-part finalize\n')


def _parse_step2_part(part_str, max_shards, max_species):
    part = str(part_str).strip()
    if part in ('prepare', 'annotate', 'finalize', 'merge'):
        return part, 0
    if part.isascii() and part.isdigit():
        idx = int(part)
        if 1 <= idx <= max(1, max_shards):
            return 'shard', idx
        raise ValueError('--step2-part shard index (%d) outside 1..%d' % (idx, max(1, max_shards)))
    m_flank = re.fullmatch(r'flank[:\-]([1-9][0-9]*)', part)
    if m_flank:
        idx = int(m_flank.group(1))
        if 1 <= idx <= max(1, max_species):
            return 'flank', idx
        raise ValueError('--step2-part flank index (%d) outside 1..%d' % (idx, max(1, max_species)))
    m_sp = re.fullmatch(r'species[:\-]([1-9][0-9]*)', part)
    if m_sp:
        idx = int(m_sp.group(1))
        if 1 <= idx <= max(1, max_species):
            return 'species', idx
        raise ValueError('--step2-part species index (%d) outside 1..%d' % (idx, max(1, max_species)))
    raise ValueError(
        '--step2-part must be prepare, 1..%d, flank:1..%d, annotate, species:1..%d, finalize, or merge'
        % (max(1, max_shards), max(1, max_species), max(1, max_species))
    )


def _run_sharded_step2(args, mode, root, state, data, dest, result, s2_case_n, s2_cid, step2_part):
    sharded_meta = state / 'step2_sharded.json'
    merged_meta = state / 'step2_merged_outputs.json'
    if done(receipt(root, 2)) and not getattr(args, 'force', False):
        return
    sp_total = _species_count(args, data)

    def _ensure_prepared():
        if sharded_meta.is_file():
            meta = load(sharded_meta)
            if meta.get('status') == 'PREPARED':
                if args.case and args.case != meta['case_n']:
                    raise ValueError('Step 2 shard count (%d) differs from prepared Step 2 (%d)' % (args.case, meta['case_n']))
                return meta
        with locked(state / 'step2_prepare.lock'):
            if sharded_meta.is_file():
                meta = load(sharded_meta)
                if meta.get('status') == 'PREPARED':
                    if args.case and args.case != meta['case_n']:
                        raise ValueError('Step 2 shard count (%d) differs from prepared Step 2 (%d)' % (args.case, meta['case_n']))
                    return meta
            if os.path.lexists(result) and not (result.is_symlink() and result.resolve() == dest):
                raise ValueError('Result path already occupied: ' + str(result))
            _a, _rows, _qid, _multi, merged = _prepare_global_dest(args, state, data, dest)
            atomic(merged_meta, json.dumps([[str(c), str(p)] for c, p in merged]))
            _write_step2_commands(args, mode, root, s2_case_n)
            meta = {'schema': 2, 'status': 'PREPARED', 'case_n': s2_case_n, 'species_n': sp_total}
            atomic(sharded_meta, json.dumps(meta))
            return meta

    def _require_shards_complete(eff_n):
        missing_s2 = [
            i for i in range(1, eff_n + 1)
            if not (done(receipt(root, 2, i)) and cs.read_case_status(str(dest), 3, i)[0] == 'DONE')
        ]
        if missing_s2 and not getattr(args, 'force', False):
            shards_sh = root / 'case_commands/step2.shards.sh'
            if shards_sh.is_file():
                commands = [ln for ln in shards_sh.read_text().splitlines() if ln.startswith('cd ')]
                script = root / '.progress/step2/missing_commands.sh'
                atomic(script, '#!/bin/sh\nset -e\n' + ''.join(commands[i - 1] + '\n' for i in missing_s2 if i <= len(commands)))
            raise ValueError('Step 2 shards incomplete; missing cases: ' + ','.join(map(str, missing_s2)))

    def _load_scoped_global_context():
        rows = cs.read_qid(str(dest / 'Query_sequences_id.txt'))
        qid = {r[0]: r for r in rows}
        multi = data['config']['mode'].startswith('multi')
        merged = [(Path(c), Path(p)) for c, p in load(merged_meta)]
        a = scoped(args, dest)
        a.target_resolved = rows[0][0] if rows else ''
        if multi:
            a.hid_species = cs.qid_rows_hid_species(rows, fls=getattr(a, 'fls', None))
        return a, rows, qid, multi, merged

    part_kind, part_idx = ('merge', 0)
    if step2_part is not None:
        part_kind, part_idx = _parse_step2_part(step2_part, s2_case_n, sp_total)

    if part_kind == 'prepare':
        meta = _ensure_prepared()
        print('[step2] prepared global workspace for %d shards (%d species): %s'
              % (meta['case_n'], meta.get('species_n', sp_total), dest), flush=True)
        return

    if s2_cid > 0:
        meta = _ensure_prepared()
        eff_n = meta['case_n']
        if s2_cid > eff_n:
            raise ValueError('case-id exceeds Step 2 case count (%d)' % eff_n)
        s2_status = receipt(root, 2, s2_cid)
        with locked(state / ('step2_case%d.lock' % s2_cid)):
            if done(s2_status) and cs.read_case_status(str(dest), 3, s2_cid)[0] == 'DONE':
                return
            atomic(s2_status, 'RUNNING\n')
            cmd_str = 'step2 shard %d/%d' % (s2_cid, eff_n)
            cs.mark_case_start(str(dest), 3, s2_cid, command=cmd_str)
            try:
                rows = cs.read_qid(str(dest / 'Query_sequences_id.txt'))
                a = scoped(args, dest)
                a.step = '3'
                a.case = eff_n
                a.case_id = s2_cid
                a.target_resolved = rows[0][0] if rows else ''
                if data['config']['mode'].startswith('multi'):
                    a.hid_species = cs.qid_rows_hid_species(rows, fls=getattr(a, 'fls', None))
                cs.step3_inferhgt(a)
                cs.mark_case_done(str(dest), 3, s2_cid)
                atomic(s2_status, 'DONE\n')
            except BaseException as exc:
                cs.mark_case_failed(str(dest), 3, s2_cid, command=cmd_str, err_tail=repr(exc))
                atomic(s2_status, 'FAILED\n')
                raise
        return

    if part_kind == 'flank':
        if not sharded_meta.is_file():
            raise ValueError('Run Step 2 shards (--step 2 --case N --case-id 1..N) before --step2-part flank:%d' % part_idx)
        meta = load(sharded_meta)
        eff_n = meta['case_n']
        if args.case and args.case != eff_n:
            raise ValueError('Step 2 shard count (%d) differs from prepared Step 2 (%d)' % (args.case, eff_n))
        _require_shards_complete(eff_n)
        flank_rec = step2_stage_receipt(root, 'flank%d' % part_idx)
        with locked(state / ('step2_flank%d.lock' % part_idx)):
            if not getattr(args, 'force', False) and done(flank_rec):
                return
            atomic(flank_rec, 'RUNNING\n')
            try:
                a, _rows, _qid, _multi, _merged = _load_scoped_global_context()
                cs.step4_annotate_flank_species(a, part_idx)
                atomic(flank_rec, 'DONE\n')
            except BaseException:
                atomic(flank_rec, 'FAILED\n')
                raise
        return

    if part_kind == 'annotate':
        with locked(state / 'step2_annotate.lock'):
            ann_rec = step2_stage_receipt(root, 'annotate')
            if not getattr(args, 'force', False) and done(ann_rec) and (dest / '.global_annotated.json').is_file():
                return
            if not sharded_meta.is_file():
                raise ValueError('Run Step 2 shards (--step 2 --case N --case-id 1..N) before --step2-part annotate')
            meta = load(sharded_meta)
            eff_n = meta['case_n']
            if args.case and args.case != eff_n:
                raise ValueError('Step 2 shard count (%d) differs from prepared Step 2 (%d)' % (args.case, eff_n))
            _require_shards_complete(eff_n)
            atomic(ann_rec, 'RUNNING\n')
            try:
                a, _rows, qid, multi, merged = _load_scoped_global_context()
                _annotate_and_distribute_global_dest(args, state, data, dest, a, qid, multi, merged, case_n=eff_n)
                (root / '.progress/step2/missing_commands.sh').unlink(missing_ok=True)
                atomic(ann_rec, 'DONE\n')
            except BaseException:
                atomic(ann_rec, 'FAILED\n')
                raise
        return

    if part_kind == 'species':
        ann_rec = step2_stage_receipt(root, 'annotate')
        if not (done(ann_rec) and (dest / '.global_annotated.json').is_file()):
            raise ValueError('Run --step2-part annotate before --step2-part species:%d' % part_idx)
        sp_rec = step2_stage_receipt(root, 'species%d' % part_idx)
        with locked(state / ('step2_species%d.lock' % part_idx)):
            if not getattr(args, 'force', False) and done(sp_rec):
                return
            atomic(sp_rec, 'RUNNING\n')
            try:
                a, _rows, _qid, multi, _merged = _load_scoped_global_context()
                if multi:
                    stems = cs.species_stems(a)
                    stem = stems[part_idx - 1]
                    sp = cs.per_species_args(a, part_idx - 1, stem)
                    _run_one_species_postprocess(sp)
                    atomic(state / 'species_postprocess' / ('species%d.json' % part_idx),
                           json.dumps({'species_index': part_idx, 'stem': stem, 'status': 'DONE'}))
                else:
                    _run_one_species_postprocess(a)
                atomic(sp_rec, 'DONE\n')
            except BaseException:
                atomic(sp_rec, 'FAILED\n')
                raise
        return

    if part_kind == 'finalize':
        with locked(state / 'final.lock'):
            if done(receipt(root, 2)) and not getattr(args, 'force', False):
                return
            if not sharded_meta.is_file():
                raise ValueError('Run Step 2 shards and --step2-part annotate/species before --step2-part finalize')
            meta = load(sharded_meta)
            eff_n = meta['case_n']
            if args.case and args.case != eff_n:
                raise ValueError('Step 2 shard count (%d) differs from prepared Step 2 (%d)' % (args.case, eff_n))
            _require_shards_complete(eff_n)
            ann_rec = step2_stage_receipt(root, 'annotate')
            if not (done(ann_rec) and (dest / '.global_annotated.json').is_file()):
                raise ValueError('Run --step2-part annotate before --step2-part finalize')
            multi = data['config']['mode'].startswith('multi')
            if multi:
                missing_sp = [
                    k for k in range(1, sp_total + 1)
                    if not done(step2_stage_receipt(root, 'species%d' % k))
                ]
                if missing_sp and not getattr(args, 'force', False):
                    sp_sh = root / 'case_commands/step2.species.sh'
                    if sp_sh.is_file():
                        commands = [ln for ln in sp_sh.read_text().splitlines() if ln.startswith('cd ')]
                        script = root / '.progress/step2/missing_species_commands.sh'
                        atomic(script, '#!/bin/sh\nset -e\n' + ''.join(commands[i - 1] + '\n' for i in missing_sp if i <= len(commands)))
                    raise ValueError('Step 2 species workers incomplete; missing species: ' + ','.join(map(str, missing_sp)))
            if os.path.lexists(result) and not (result.is_symlink() and result.resolve() == dest):
                raise ValueError('Result path already occupied: ' + str(result))
            _publish_result_and_species_links(root, dest, result, multi, args)
            (root / '.progress/step2/missing_commands.sh').unlink(missing_ok=True)
            (root / '.progress/step2/missing_species_commands.sh').unlink(missing_ok=True)
            atomic(receipt(root, 2), 'DONE\n')
        return

    with locked(state / 'final.lock'):
        if done(receipt(root, 2)) and not getattr(args, 'force', False):
            return
        if not sharded_meta.is_file():
            raise ValueError('Run Step 2 shards (--step 2 --case N --case-id 1..N) before --step2-part merge')
        meta = load(sharded_meta)
        eff_n = meta['case_n']
        if args.case and args.case != eff_n:
            raise ValueError('Step 2 shard count (%d) differs from prepared Step 2 (%d)' % (args.case, eff_n))
        _require_shards_complete(eff_n)
        if os.path.lexists(result) and not (result.is_symlink() and result.resolve() == dest):
            raise ValueError('Result path already occupied: ' + str(result))
        a, _rows, qid, multi, merged = _load_scoped_global_context()
        _finalize_global_dest(args, state, data, dest, a, qid, multi, merged,
                              case_n=eff_n, track_species_receipts=True)
        atomic(step2_stage_receipt(root, 'annotate'), 'DONE\n')
        _publish_result_and_species_links(root, dest, result, multi, args)
        (root / '.progress/step2/missing_commands.sh').unlink(missing_ok=True)
        (root / '.progress/step2/missing_species_commands.sh').unlink(missing_ok=True)
        atomic(receipt(root, 2), 'DONE\n')


def _write_step1_prefilter_summary(root, state, data, workers=1):
    """Aggregate Step-1 `.prefilter.json` receipts into `<workdir>/prefilter_summary.json` and log `core_skipped`."""
    scope_pairs = _family_scope_pairs(state, data['families'], threads=workers)
    gate_files = []
    for _gid, w in scope_pairs:
        fd = w / 'filesdir'
        if fd.is_dir():
            gate_files.extend(sorted(fd.glob('*.prefilter.json')))
    if not gate_files:
        return None
    import early_prefilter
    summary = early_prefilter.report(
        (load(p) for p in gate_files), state / 'shared/prefilter', 'shared',
        summary_path=state / 'shared/prefilter/prefilter_summary.json',
    )
    early_prefilter.write(state / 'shared/prefilter/shared.HGT_prefilter_summary.json', summary)
    atomic(Path(root) / 'prefilter_summary.json', json.dumps(summary, indent=2, sort_keys=True) + '\n')
    print(
        '[prefilter] Step 1 summary: total_subgroups=%d, core_skipped=%d (%d pure-CORE subgroups), '
        'homology_rejected=%d, passed=%d, unresolved=%d'
        % (
            summary['total_representatives'],
            summary['core_skipped'],
            summary['core_skipped_representatives'],
            summary['homology_rejected_representatives'],
            summary['passed'],
            summary['unresolved'],
        ),
        flush=True,
    )
    return summary


def receipt(root, step, cid=0):
    return root / '.progress' / ('step%d' % step) / ('case%d' % cid if cid else 'all')


def done(path):
    return path.is_file() and path.read_text().splitlines()[:1] == ['DONE']


from run_status import tracked


def worker_count(data):
    return len(data['case_schedule']['workers']) if 'case_schedule' in data else data['case_n']


def resolve_worker(data, slot):
    if not 1 <= slot <= worker_count(data):
        raise ValueError('case-id exceeds effective case count')
    if slot <= data['case_n']:
        return slot, False
    cid = data['case_schedule']['workers'][slot - 1]
    if not 1 <= cid <= data['case_n'] or 'query_orthology' not in data:
        raise ValueError('Invalid cooperative worker assignment')
    return cid, True


@tracked
def run(args, mode, split):
    if args.step not in ('0', '1', '2', 'all') or min(args.case, args.case_id) < 0:
        raise ValueError('Use --step 0, 1, 2 or all and non-negative case selectors')
    if min(args.th, args.pj) < 1:
        raise ValueError('Threads and worker parallelism must be positive')
    if not 0 <= getattr(args, 'tail_helpers', 0) <= 8:
        raise ValueError('--tail-helpers must be between 0 and 8')
    if args.max_active_cases is not None and args.max_active_cases < 1:
        raise ValueError('--max-active-cases must be positive')
    if getattr(args, 'prefilter_only', False) and args.step == '2':
        raise ValueError('--prefilter-only ends at Step 1')
    step2_part = getattr(args, 'step2_part', None)
    if step2_part is not None and args.step != '2':
        raise ValueError('--step2-part requires --step 2')
    if args.case_id and args.step not in ('1', '2'):
        raise ValueError('--case-id selects a step 1 or step 2 worker')
    root = Path(args.workdir)
    state = root / '.hgtstart6'
    manifest = root / 'case_commands/manifest.json'
    if getattr(args,'sst',None) is None:
        if manifest.is_file():
            args.sst=load(manifest)['config']['parameters'].get('sst','diamond')
        elif (state/'assemblies/plan.json').is_file():
            args.sst=load(state/'assemblies/plan.json')['key']['config']['parameters'].get('sst','diamond')
        else:
            args.sst='mmseqs'
    if args.clust is None:
        args.clust = (load(manifest)['config']['parameters']['clust']
                      if manifest.is_file() else 'hog+revolutionhtl')
    if mode == 'singleseq' and args.clust == 'hog+revolutionhtl':
        raise ValueError('singleseq does not support query orthology')
    if args.step in ('0', 'all') and not state.exists():
        if any(p.name not in ('logs', '.hgtstart6') for p in root.iterdir()):
            raise ValueError('Choose a fresh workdir for hgtstart6')
        state.mkdir(exist_ok=True)
    if not state.is_dir():
        raise ValueError('Run --step 0 in this workdir first')
    if getattr(args, 'step0_part', None) is not None:
        import step0_assemblies
        return step0_assemblies.run(args, mode, split, state, manifest)
    if args.step in ('0', 'all'):
        with locked(state / 'prepare.lock'):
            if (state / 'assemblies').exists() and not manifest.exists():
                raise ValueError('This Step 0 uses assembly workers. Complete --step0-part merge first.')
            data = prepare(args, mode, split, state, manifest)
            check_config(args, mode, data)
            atomic(receipt(root, 0), 'DONE\n')
    if not done(receipt(root, 0)):
        raise ValueError('Step 0 is incomplete')
    data = reconcile_prefilter_retune(args, mode, root, state, manifest, load(manifest))
    check_config(args, mode, data)
    args.representative_round1 = data.get('representative_round1', False)
    if args.step == '1' and args.case_id:
        cid, helper = resolve_worker(data, args.case_id)
        if helper:
            args = copy.copy(args)
            args.case_id = cid
            args.unit_worker = True
    if args.step in ('1', 'all'):
        is_uw = bool(getattr(args, 'unit_worker', False)
                     or os.environ.get('HGTSTART_UNIT_WORKER', '').lower() in ('1', 'true', 'yes'))
        args.lean_scratch = data.get('lean_scratch', False) or getattr(args, 'lean_scratch', False)
        if args.th * args.pj > wp.budget():
            print('[Step 1] WARNING: -th times -pj exceeds detected worker CPUs', file=sys.stderr)
        for args, cid, is_uw in wp.assignments(root, data, args, is_uw):
            status = receipt(root, 1, cid)
            with ExitStack() as case_stack:
                if not is_uw:
                    case_stack.enter_context(locked(state / ('case%d.lock' % cid)))
                if done(status):
                    continue
                fresh = not status.exists()
                if not is_uw:
                    atomic(status, 'WAITING_FOR_STORAGE\n')
                slot_cid = (cid + os.getpid()) if is_uw else cid
                try:
                    with storage_slot(state, slot_cid, data['max_active_cases'], data['node_scratch']) as (scratch, staging):
                        started = time.monotonic()
                        if not is_uw:
                            atomic(status, 'RUNNING\n')
                            progress = wp.Progress(root, cid, data, args)
                            case_stack.callback(progress.close)
                        else:
                            progress = None
                        rows = {r[0]: r for r in cs.read_qid(state / 'prepared/Query_sequences_id.txt')}
                        gids = data['cases'][cid-1]
                        scan = scratch / 'scan'
                        import presets
                        cohort_lca = presets.resolve_run_cohort_lca(args)
                        all_step0_cores = (
                            cs.load_step0_core_nids(
                                state / 'prepared', rows, fls=getattr(args, 'fls', None),
                                multi=data['config']['mode'].startswith('multi'),
                            )
                            if (cs.prefilter_core_bypass_enabled(args) or cohort_lca is not None)
                            else frozenset()
                        )
                        core_nids = all_step0_cores if cs.prefilter_core_bypass_enabled(args) else frozenset()
                        c_args = copy.copy(args)
                        c_args.core_nids = core_nids
                        c_args._progress7 = progress
                        c_args.dual_scope_core_nids = all_step0_cores
                        c_args.cohort_lca_taxid = cohort_lca.taxid if cohort_lca is not None else None
                        c_args.cohort_distinct_taxids = set(cohort_lca.distinct_taxids) if cohort_lca is not None else set()
                        if getattr(args, 'trees_from_off', None):
                            from prefilter_continue import build_case
                            build_case(c_args, state, gids, data, rows, scratch, staging)
                        else:
                            decisions = {}
                            if 'query_orthology' in data:
                                import query_orthology
                                decisions = query_orthology.case_plan(c_args, gids, data['families'], rows, state, scratch,
                                                                      data['query_orthology']['query_residues'],
                                                                      cs._storage_lock_fds,
                                                                      data['query_orthology'].get('representative_policy'),
                                                                      core_nids=core_nids)
                            plans = None
                            if data.get('representative_scans'):
                                plans = plan_scans(c_args, state, gids, data['families'], decisions, scratch,
                                                   core_nids=core_nids)
                            if core_nids and plans is not None:
                                case_core_subs = sum(
                                    1 for g in gids if g in plans
                                    for _r, sub_m in plans[g] if _is_pure_core_members(sub_m, core_nids)
                                )
                                case_core_qs = sum(
                                    len(sub_m) for g in gids if g in plans
                                    for _r, sub_m in plans[g] if _is_pure_core_members(sub_m, core_nids)
                                )
                                if case_core_qs:
                                    print(
                                        '[prefilter] case %d: bypassing %d Step-0 CORE queries '
                                        '(%d pure-CORE subgroups) before homology search & tree building'
                                        % (cid, case_core_qs, case_core_subs),
                                        flush=True,
                                    )
                            scan_ids = {}
                            for gid, record in decisions.items():
                                if 'orthology_groups' not in record:
                                    continue
                                unit_of = {n:group[0] for group in record['orthology_groups'] for n in group}
                                domain_queries = {g[0]:[] for g in record['orthology_groups']}
                                for rep, sub_m in plans[gid]:
                                    if _is_pure_core_members(sub_m, core_nids):
                                        continue
                                    domain_queries[unit_of[rep]].extend(record.get('tree_queries', {}).get(rep, [rep]))
                                record['domain_queries'] = domain_queries
                                u_root = state / 'families' / str(gid) / 'units'
                                scan_ids[gid] = [
                                    n for u_i, grp in enumerate(record['orthology_groups'])
                                    if not (u_root / str(u_i) / 'outputs.json').is_file()
                                    and not _is_pure_core_members(grp, core_nids)
                                    for n in domain_queries[grp[0]]
                                ]
                            if progress:
                                progress.update(force=True, phase='scan')
                            scan_case(c_args, state, gids, data['families'], scan, plans, scan_ids,
                                      core_nids=core_nids)
                            case_ex = ex_case(c_args, state, cid, gids, data['families'], rows, plans, decisions, scratch)
                            case_vog = vog_case(c_args, state, cid, gids, data['families'], rows, plans, decisions, scratch)
                            c_args.pool_cache_dir = str(scratch / 'case_pool_cache')
                            for number, gid in enumerate(gids):
                                if progress:
                                    progress.update(phase='family', family=gid, finished_families=number,
                                                    available=0, units=None)
                                worker = typed_family if gid in scan_ids else family
                                worker(c_args, state, gid, data['families'][gid], rows, scan / str(gid),
                                       scratch, staging, decisions.get(gid),
                                       plans.get(gid) if plans is not None else None,
                                       case_ex=case_ex, case_vog=case_vog)
                                if args.lean_scratch:
                                    remove(scratch / 'case_pool_cache')
                                if progress:
                                    progress.update(finished_families=number+1, available=0)
                except BaseException:
                    if not is_uw:
                        atomic(status, 'FAILED\n')
                    raise
                if is_uw:
                    continue
                if not all((state / 'families' / str(g) / 'outputs.json').is_file() for g in data['cases'][cid-1]):
                    atomic(status, 'FAILED\n')
                    raise RuntimeError('Primary case %d has missing family checkpoints' % cid)
                atomic(status, 'DONE\n')
                if (fresh and 'case_schedule' in data and
                        not (root / 'case_commands/assisted' / ('%d.json' % cid)).exists()):
                    record = case_balance.sample(data, cid, time.monotonic() - started, args.th * args.pj)
                    if record is not None:
                        try:
                            atomic(root / 'case_commands/timings' / ('case%d.json' % cid), json.dumps(record) + '\n')
                        except OSError as exc:
                            print('[timing] receipt could not be written: %s' % exc, file=sys.stderr)
        if all(done(receipt(root, 1, i)) for i in range(1, data['case_n'] + 1)):
            if str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes'):
                _write_step1_prefilter_summary(root, state, data, workers=max(1, args.th * args.pj))
            cs.write_step_complete_summary(args.workdir, 1)
            (root / '.progress/step1/missing_commands.sh').unlink(missing_ok=True)
    if getattr(args, 'prefilter_only', False):
        return
    if args.step in ('2', 'all'):
        missing = [i for i in range(1, data['case_n'] + 1) if not done(receipt(root, 1, i))]
        if missing:
            worker_lines = (manifest.parent / 'step1.commands.sh').read_text().splitlines()
            commands = [line for line in worker_lines if line.startswith('cd ')]
            script = root / '.progress/step1/missing_commands.sh'
            atomic(script, '#!/bin/sh\nset -e\n' + ''.join(commands[i-1] + '\n' for i in missing))
            raise ValueError('Step 1 incomplete; missing cases: ' + ','.join(map(str, missing)))
        result = root / 'results'
        dest = state / 'global'
        sharded_meta = state / 'step2_sharded.json'
        if args.step == '2' and (step2_part is not None or args.case_id > 0 or sharded_meta.is_file()):
            saved_s2_n = load(sharded_meta)['case_n'] if sharded_meta.is_file() else None
            s2_case_n = args.case or saved_s2_n or data['case_n']
            s2_cid = args.case_id
            sp_total = _species_count(args, data)
            if step2_part is not None:
                part_kind, part_idx = _parse_step2_part(step2_part, s2_case_n, sp_total)
                if part_kind == 'shard':
                    if args.case_id and args.case_id != part_idx:
                        raise ValueError('Conflicting --case-id and --step2-part')
                    s2_cid = part_idx
                else:
                    if args.case_id:
                        raise ValueError('Do not combine --case-id with --step2-part ' + str(step2_part))
                    s2_cid = 0
            elif s2_cid > max(1, s2_case_n):
                raise ValueError('case-id exceeds Step 2 case count (%d)' % max(1, s2_case_n))
            return _run_sharded_step2(args, mode, root, state, data, dest, result, s2_case_n, s2_cid, step2_part)
        with locked(state / 'final.lock'):
            if done(receipt(root, 2)):
                return
            if os.path.lexists(result) and not (result.is_symlink() and result.resolve() == dest):
                raise ValueError('Result path already occupied: ' + str(result))
            assemble(args, state, data, dest)
            _publish_result_and_species_links(root, dest, result, data['config']['mode'].startswith('multi'), args)
            atomic(receipt(root, 2), 'DONE\n')


LEGACY_PARAMETER_DEFAULTS = {
    'pdelta': 0.0,
    'pdelta_n': 3,
    'root_method': 'mad',
    'root_window': 0.05,
    'root_outgroup': None,
    'no_probe': False,
    'no_throttle': False,
    'probe_gain': (0.05, 1.25),
    'probe_max_th': (16, 64),
    'probe_step2': False,
    'pfminrank': None,
    'shared_cache_dir': None,
    'gtdb_tip_taxa': None,
    'timetree_dir': None,
    'direction_outgroup_assist': False,
    'direction_local_dtl': False,
    'orphan_ai_pseudocount': False,
    'orphan_ai_max_eout': 1e-10,
    'orphan_ai_donor_domains': 'Bacteria,Archaea,Fungi,Viruses',
    'preset': None,
    'dual_scope': 'off',
}


def normalize_legacy_config(actual_cfg, saved_cfg):
    actual = {'mode': actual_cfg['mode'], 'parameters': dict(actual_cfg['parameters'])}
    saved_params = saved_cfg['parameters']
    for k in IGNORED_RUNTIME_PARAMETERS:
        if k in saved_params:
            actual['parameters'][k] = saved_params[k]
        else:
            actual['parameters'].pop(k, None)
    if actual['mode'] == 'singleseq' and 'prefilter' not in saved_params and actual['parameters'].get('prefilter') == 'off':
        for k in ('prefilter', 'pfhu', 'pfai', 'pfchs', 'pfskip', 'pft', 'pfrank', 'pfminrank'):
            actual['parameters'].pop(k, None)
    for k, default_val in LEGACY_PARAMETER_DEFAULTS.items():
        if k not in saved_params and k in actual['parameters']:
            allowed = default_val if isinstance(default_val, tuple) else (default_val,)
            if actual['parameters'][k] in allowed:
                actual['parameters'].pop(k, None)
    return actual


def is_prefilter_only_retune(actual_cfg, expected_cfg):
    """Return True iff `actual_cfg` and `expected_cfg` differ ONLY in tunable prefilter parameters."""
    if actual_cfg.get('mode') != expected_cfg.get('mode'):
        return False
    ap = actual_cfg.get('parameters', {})
    ep = expected_cfg.get('parameters', {})
    diff_keys = {k for k in set(ap) | set(ep) if ap.get(k) != ep.get(k)}
    return bool(diff_keys) and diff_keys.issubset(PREFILTER_TUNABLE_PARAMETERS)


def _refresh_scope_outputs_json(scope_dir):
    fd = scope_dir / 'filesdir'
    proj_dir = fd / 'member_projections'
    if not proj_dir.is_dir():
        return
    projs = sorted(
        (p for p in proj_dir.glob('g*.json') if not p.name.endswith('.built_tree_backup.json')),
        key=lambda p: int(p.stem[1:]) if p.stem[1:].isdigit() else 0,
    )
    outputs = []
    for p in projs:
        rec = load(p)
        outputs.extend(it['path'] for it in rec.get('outputs', ()))
    for pf_p in sorted(fd.glob('*.prefilter.json')):
        rel = str(pf_p.relative_to(scope_dir))
        if rel not in outputs:
            outputs.append(rel)
    old_out = load(scope_dir / 'outputs.json') if (scope_dir / 'outputs.json').is_file() else {}
    old_out['outputs'] = outputs
    old_out['subgroups'] = len(projs)
    atomic(scope_dir / 'outputs.json', json.dumps(old_out))


def reconcile_prefilter_retune(args, mode, root, state, manifest, data):
    """Native Prefilter Parameter Re-tuning (Incremental Delta Mode, dev19.11.5).

    When a user supplies new `-phu` / `-pdelta` / `-prefilter` parameters on an existing
    workdir:
      1. Preserves 100% of Step 0 (OMAmer, BUSCO CORE, GFF3 flanks) with zero re-computation.
      2. Preserves 100% of already-built Step 1 phylogenetic trees (0 tree rebuilds; mtime intact).
      3. Re-evaluates cached `.prefilter.json` ladders in memory; reopens ONLY the newly-passing
         delta families/units and their owning `.progress/step1/case<cid>` receipts.
      4. Updates `manifest.json` (`prefilter_retune_history`) and invalidates stale Step 2 receipts.
    """
    root = Path(root)
    state = Path(state)
    manifest = Path(manifest)
    expected = {
        'mode': data['config']['mode'],
        'parameters': {k: v for k, v in data['config']['parameters'].items() if k not in IGNORED_RUNTIME_PARAMETERS},
    }
    actual = normalize_legacy_config(config(args, mode), expected)
    if not is_prefilter_only_retune(actual, expected):
        return data

    from contextlib import ExitStack as _ES
    with _ES() as st_lock:
        # `prepare()` may already hold `prepare.lock` in the same process; flock on a new fd would block,
        # so skip re-acquiring only when called from inside `prepare()` (`args.step in ('0','all')` handled cleanly).
        if getattr(args, '_inside_prepare_lock', False) is False:
            st_lock.enter_context(locked(state / 'prepare.lock'))
        data = load(manifest)
        expected = {
            'mode': data['config']['mode'],
            'parameters': {k: v for k, v in data['config']['parameters'].items() if k not in IGNORED_RUNTIME_PARAMETERS},
        }
        actual = normalize_legacy_config(config(args, mode), expected)
        if not is_prefilter_only_retune(actual, expected):
            return data

        ap = actual['parameters']
        ep = expected['parameters']
        diff_keys = {k for k in set(ap) | set(ep) if ap.get(k) != ep.get(k)}
        ladder_same = not bool(diff_keys & {'pfrank', 'pfminrank', 'pft', 'pfskip'})
        new_pf_on = str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes')
        new_pdelta = getattr(args, 'pdelta', None)
        new_pdelta_n = getattr(args, 'pdelta_n', 3)
        min_rank = getattr(args, 'pfminrank', None)
        if min_rank is None and getattr(args, 'mode_tag', '') == 'multigenomes':
            min_rank = 'phylum'

        if (getattr(args, 'prefilter_only', False) or new_pf_on) and not (root / 'blastdir/prefilter/query-map.json').is_file():
            qid_p = state / 'prepared/Query_sequences_id.txt'
            if qid_p.is_file():
                try:
                    from prefilter_archive import publish_queries
                    publish_queries(qid_p, root / 'blastdir/prefilter', config(args, mode))
                except OSError:
                    pass

        # Detach any symlinked `_2refseq_merged` checkpoints from a prior Step 2 run before touching families
        if (state / 'global').is_dir():
            restore_merged_checkpoints(state, state / 'global')

        rows = {}
        qid_p = state / 'prepared/Query_sequences_id.txt'
        if qid_p.is_file():
            rows = {r[0]: r for r in cs.read_qid(qid_p)}
        retune_core_nids = (
            cs.load_step0_core_nids(
                state / 'prepared', rows, fls=getattr(args, 'fls', None),
                multi=data['config']['mode'].startswith('multi'),
            )
            if new_pf_on and not getattr(args, 'prefilter_only', False)
            else frozenset()
        )

        case_of_gid = {}
        for cid_idx, g_list in enumerate(data.get('cases', ()), 1):
            for g in g_list:
                case_of_gid[g] = cid_idx

        import early_prefilter
        import prefilter_archive
        fams_dir = state / 'families'
        reopened_cases = set()
        reopened_scopes = 0
        preserved_trees = 0
        tightened_trees = 0

        def _reconcile_one_gid(gid):
            fam_dir = fams_dir / str(gid)
            if not fam_dir.is_dir():
                return False, 0, 0, 0
            units_d = fam_dir / 'units'
            if units_d.is_dir():
                scopes = [u for u in units_d.iterdir() if u.is_dir() and (u / 'outputs.json').is_file()]
                is_multi_unit = True
            elif (fam_dir / 'outputs.json').is_file():
                scopes = [fam_dir]
                is_multi_unit = False
            else:
                return False, 0, 0, 0

            gid_reopened = False
            loc_reopened = 0
            loc_preserved = 0
            loc_tightened = 0

            for sc in scopes:
                proj_dir = sc / 'filesdir/member_projections'
                if not proj_dir.is_dir():
                    continue
                projs = sorted(
                    (p for p in proj_dir.glob('g*.json') if not p.name.endswith('.built_tree_backup.json')),
                    key=lambda p: int(p.stem[1:]) if p.stem[1:].isdigit() else 0,
                )
                scope_needs_rebuild = False
                scope_modified = False
                has_built_subgroup = False

                for proj_p in projs:
                    proj = load(proj_p)
                    rep = proj['representative']
                    is_flank = len(rows.get(rep, ())) > 9 and rows[rep][9] == 'FLANKING'
                    if is_flank:
                        has_built_subgroup = True
                        continue
                    pf_p = sc / 'filesdir' / (rep + '.prefilter.json')
                    old_gate = load(pf_p) if pf_p.is_file() else None
                    backup_p = proj_p.with_name(proj_p.stem + '.built_tree_backup.json')
                    was_rejected = (
                        proj.get('search_evidence_mode') == 'round1_rejected'
                        or (not proj.get('tree_available')
                            and old_gate is not None
                            and old_gate.get('decision') == 'reject')
                    )

                    if not new_pf_on:
                        if was_rejected:
                            if backup_p.is_file():
                                restored = load(backup_p)
                                atomic(proj_p, json.dumps(restored, sort_keys=True) + '\n')
                                pf_p.unlink(missing_ok=True)
                                scope_modified = True
                                loc_preserved += 1
                                has_built_subgroup = True
                            else:
                                scope_needs_rebuild = True
                        else:
                            has_built_subgroup = True
                            loc_preserved += 1
                            if pf_p.is_file():
                                pf_p.unlink(missing_ok=True)
                                scope_modified = True
                        continue

                    new_gate = None
                    proj_members = proj.get('members', [rep])
                    if (old_gate is not None and (old_gate.get('core_bypass') or old_gate.get('reason') == early_prefilter.STEP0_CORE_BYPASS_REASON)):
                        new_gate = copy.deepcopy(old_gate)
                    elif _is_pure_core_members(proj_members, retune_core_nids):
                        new_gate = early_prefilter.make_core_bypass_record(rep, members=proj_members)
                    elif ladder_same and old_gate is not None:
                        new_gate = early_prefilter.re_evaluate_record(
                            old_gate, args.pfhu, args.pfai, args.pfchs,
                            pdelta=new_pdelta, pdelta_n=new_pdelta_n,
                        )
                    if new_gate is None and (sc / 'blastdir' / (rep + '.json')).is_file():
                        try:
                            paths = prefilter_archive.read(sc / 'blastdir', rep)
                            new_gate = early_prefilter.evaluate(
                                rep, paths, rep.rsplit('@@', 1)[-1],
                                early_prefilter.taxonomy(args.db, state / 'shared/taxonomy-cache'),
                                [args.pfhu, args.pfai, args.pfchs], args.pfrank, args.pft, args.pfskip,
                                (new_pdelta_n, new_pdelta) if new_pdelta is not None else None,
                                min_rank=min_rank,
                            )
                            new_gate['all_bucket_hits'] = True
                        except Exception:
                            new_gate = None

                    if new_gate is not None and old_gate is not None and 'flank_majority' in old_gate:
                        new_gate['flank_majority'] = old_gate['flank_majority']
                        if new_gate.get('decision') != 'reject' and all(
                            v in ('foreign', 'not_passed') for v in new_gate['flank_majority'].values()
                        ):
                            new_gate.update(decision='reject', reason='flank_top5_not_passed')

                    if new_gate is None:
                        if not was_rejected:
                            has_built_subgroup = True
                        scope_needs_rebuild = True
                        continue

                    if was_rejected and new_gate['decision'] == 'reject':
                        early_prefilter.write(pf_p, new_gate)
                        proj['outputs'] = [{
                            'member': rep,
                            'source_query': rep,
                            'source': pf_p.name,
                            'path': str(pf_p.relative_to(sc)),
                            'sha256': digest(pf_p),
                        }]
                        proj['search_evidence_mode'] = 'round1_rejected'
                        proj['tree_available'] = False
                        atomic(proj_p, json.dumps(proj, sort_keys=True) + '\n')
                        scope_modified = True
                    elif was_rejected and new_gate['decision'] != 'reject':
                        if backup_p.is_file():
                            early_prefilter.write(pf_p, new_gate)
                            restored = load(backup_p)
                            atomic(proj_p, json.dumps(restored, sort_keys=True) + '\n')
                            scope_modified = True
                            has_built_subgroup = True
                            loc_preserved += 1
                        else:
                            scope_needs_rebuild = True
                    elif not was_rejected and new_gate['decision'] != 'reject':
                        has_built_subgroup = True
                        loc_preserved += 1
                        if pf_p.is_file() or new_pf_on:
                            early_prefilter.write(pf_p, new_gate)
                            scope_modified = True
                    else:
                        # Tightened: pass -> reject; back up built tree projection without deleting .treefile!
                        if not backup_p.is_file():
                            atomic(backup_p, json.dumps(proj, sort_keys=True) + '\n')
                        early_prefilter.write(pf_p, new_gate)
                        rej_proj = {
                            'schema': 1,
                            'gid': proj.get('gid', 0),
                            'representative': rep,
                            'tree_available': False,
                            'search_only': False,
                            'search_evidence_mode': 'round1_rejected',
                            'members': proj.get('members', [rep]),
                            'outputs': [{
                                'member': rep,
                                'source_query': rep,
                                'source': pf_p.name,
                                'path': str(pf_p.relative_to(sc)),
                                'sha256': digest(pf_p),
                            }],
                        }
                        atomic(proj_p, json.dumps(rej_proj, sort_keys=True) + '\n')
                        scope_modified = True
                        loc_tightened += 1

                if scope_needs_rebuild:
                    gid_reopened = True
                    loc_reopened += 1
                    rel_sc = sc.relative_to(fams_dir)
                    pub_arch = root / 'blastdir/prefilter' / rel_sc
                    if pub_arch.exists() or pub_arch.is_symlink():
                        remove(pub_arch)
                    partial_dst = sc.with_name(sc.name + '.partial_trees')
                    if has_built_subgroup:
                        remove(partial_dst)
                        os.rename(sc, partial_dst)
                    else:
                        remove(sc)
                    if is_multi_unit:
                        (fam_dir / 'outputs.json').unlink(missing_ok=True)
                        if units_d.is_dir() and not any(units_d.iterdir()):
                            remove(fam_dir)
                elif scope_modified:
                    _refresh_scope_outputs_json(sc)

            return gid_reopened, loc_reopened, loc_preserved, loc_tightened

        if fams_dir.is_dir():
            total_gids = len(data.get('families', ()))
            if total_gids >= 64:
                from concurrent.futures import ThreadPoolExecutor
                with ThreadPoolExecutor(max_workers=16) as pool:
                    for gid, (g_reop, l_reop, l_pres, l_tight) in enumerate(
                        pool.map(_reconcile_one_gid, range(total_gids))
                    ):
                        reopened_scopes += l_reop
                        preserved_trees += l_pres
                        tightened_trees += l_tight
                        if g_reop and gid in case_of_gid:
                            reopened_cases.add(case_of_gid[gid])
            else:
                for gid in range(total_gids):
                    g_reop, l_reop, l_pres, l_tight = _reconcile_one_gid(gid)
                    reopened_scopes += l_reop
                    preserved_trees += l_pres
                    tightened_trees += l_tight
                    if g_reop and gid in case_of_gid:
                        reopened_cases.add(case_of_gid[gid])

        for cid in reopened_cases:
            receipt(root, 1, cid).unlink(missing_ok=True)
        if reopened_cases:
            (root / '.progress/step1/all').unlink(missing_ok=True)

        # Invalidate stale Step 2 receipts & symlinked results so Step 2 re-runs cleanly on updated candidate set
        remove(root / '.progress/step2')
        (state / 'step2_sharded.json').unlink(missing_ok=True)
        (state / 'step2_merged_outputs.json').unlink(missing_ok=True)
        remove(state / 'species_postprocess')
        res_link = root / 'results'
        if res_link.is_symlink() and res_link.resolve() == (state / 'global').resolve():
            res_link.unlink()

        old_pf_snap = {k: ep.get(k) for k in sorted(PREFILTER_TUNABLE_PARAMETERS) if k in ep}
        new_cfg = config(args, mode)
        new_pf_snap = {k: new_cfg['parameters'].get(k) for k in sorted(PREFILTER_TUNABLE_PARAMETERS) if k in new_cfg['parameters']}
        data.setdefault('prefilter_retune_history', []).append({
            'timestamp': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
            'previous': old_pf_snap,
            'updated': new_pf_snap,
            'preserved_trees': preserved_trees,
            'tightened_trees': tightened_trees,
            'reopened_scopes': reopened_scopes,
            'reopened_cases': sorted(reopened_cases),
        })
        data['config'] = new_cfg
        data.pop('stages', None)
        write_commands(args, data, manifest, mode)
        print('[prefilter-retune] incremental delta mode (%s -> %s): preserved %d built trees (0 rebuilt), '
              'tightened %d trees, reopened %d delta scopes across %d/%d cases'
              % (old_pf_snap, new_pf_snap, preserved_trees, tightened_trees,
                 reopened_scopes, len(reopened_cases), data.get('case_n', 0)), flush=True)
        return data


STEP2_RETUNABLE_PARAMETERS = frozenset({
    'cut', 'cutoff', 'ssn', 'ssnode', 'asn', 'asnode', 'ogs', 'outgroups',
    'mrn', 'min_recipient_nodes', 'mdn', 'min_donor_nodes',
    'flank_n', 'flank_neighbors', 'txr', 'taxonresolution', 'taxonomic_range',
    'minAI', 'min_ai', 'minHU', 'min_hu', 'minHBL', 'min_hbl', 'minCH', 'min_ch',
    'orphan_ai_pseudocount', 'orphan_ai_max_eout', 'orphan_ai_donor_domains',
    'direction_outgroup_assist', 'direction_local_dtl',
    'timeHGT', 'savestoragespace', 'sss', 'target',
    'preset', 'dual_scope',
})

def check_config(args, mode, data):
    step_val = getattr(args, 'step', None)
    if str(step_val) == '2' and getattr(args, 'force', False):
        return
    if args.max_active_cases and step_val != '2' and min(args.max_active_cases, worker_count(data)) != data['max_active_cases']:
        raise ValueError('Storage concurrency differs from the prepared manifest')
    if args.node_scratch and not data['node_scratch']:
        raise ValueError('Storage location differs from the prepared manifest')
    skip_keys = IGNORED_RUNTIME_PARAMETERS | (STEP2_RETUNABLE_PARAMETERS if str(step_val) == "2" else frozenset())
    expected = {
        'mode': data['config']['mode'],
        'parameters': {k: v for k, v in data['config']['parameters'].items() if k not in skip_keys},
    }
    actual = normalize_legacy_config(config(args, mode), expected)
    for k in skip_keys:
        actual['parameters'].pop(k, None)
    if actual != expected:
        raise ValueError('Run parameters differ from the prepared manifest')
    if args.case and step_val != '2' and args.case not in (data['requested'], data['case_n']):
        raise ValueError('Case partition differs from the prepared manifest')


def check_step(argv):
    p = argparse.ArgumentParser()
    p.add_argument('--check-step', type=int, choices=(0, 1, 2), required=True)
    p.add_argument('--workdir', '-workdir', required=True)
    opt = p.parse_args(argv)
    root = Path(opt.workdir)
    step = opt.check_step
    sharded_meta = root / '.hgtstart6/step2_sharded.json'
    if step == 2 and sharded_meta.is_file() and not done(receipt(root, 2, 0)):
        meta = load(sharded_meta)
        count = meta['case_n']
        missing = [str(i) for i in range(1, count + 1) if not done(receipt(root, 2, i))]
        done_cnt = count - len(missing)
        if not missing:
            sp_n = int(meta.get('species_n', 0) or 0)
            ann_rec = step2_stage_receipt(root, 'annotate')
            sp_recs = [step2_stage_receipt(root, 'species%d' % k) for k in range(1, sp_n + 1)] if sp_n > 1 else []
            if ann_rec.exists() or any(p.exists() for p in sp_recs):
                pending_parts = []
                if not done(ann_rec):
                    pending_parts.append('annotate')
                if sp_n > 1:
                    for k in range(1, sp_n + 1):
                        if not done(step2_stage_receipt(root, 'species%d' % k)):
                            pending_parts.append('species:%d' % k)
                pending_parts.append('finalize')
                sp_done = sum(1 for p in sp_recs if done(p))
                extra = ('; species %d/%d DONE' % (sp_done, sp_n)) if sp_n > 1 else ''
                print('%d/%d shards DONE%s missing: %s' % (done_cnt, count, extra, ','.join(pending_parts)))
                return 1
            missing = ['merge']
        print('%d/%d shards DONE%s' % (done_cnt, count, ' missing: ' + ','.join(missing)))
        return 1
    count = load(root / 'case_commands/manifest.json')['case_n'] if step == 1 else 1
    missing = [i for i in range(1, count+1) if not done(receipt(root, step, i if step == 1 else 0))]
    print('%d/%d DONE%s' % (count-len(missing), count,
                            ' missing: ' + ','.join(map(str, missing)) if missing else ''))
    return int(bool(missing))
