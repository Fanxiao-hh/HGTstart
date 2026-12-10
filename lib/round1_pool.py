#!/usr/bin/env python3
"""round1_pool — 两轮门禁管线的第一轮: 组级候选池批处理 (2026-11-11 用户设计).

每 HOG 组一次 (组 = 最小运行单元):
  组内每个 query 跑 buildtree --round1 (三管线搜索 + 10x Pick)
  → 收集选中 NID 清单 + 桶来源
  → 序列提取 (MAIN=search_db.faa, EX=exclude/subdb 分桶, VOG=vog.faa)
  → sha256 去重 → round2.faa → makedb → receipt (.round2_inputs.json)

receipt 指纹 = 数据库签名 + query 集合 + 树参数 (case 不变字段, 同 ex_step2 经验:
per-case 变量 representatives/step1_sources 不进指纹)。
"""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import argparse
import copy
import fcntl
import gzip
import hashlib
import json
import os
import subprocess
import sys

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(BASE_DIR, 'lib'))
sys.path.insert(0, BASE_DIR)

VERSION = '1.0'


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def load_nids(path):
    nids = []
    if not os.path.isfile(path):
        return nids
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                nids.append(line)
    return nids


def load_bucket_map(path):
    """nid -> bucket (from buildtree --round1's .buckets.tsv)."""
    m = {}
    if not os.path.isfile(path):
        return m
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            a = line.split('\t')
            if len(a) >= 2 and a[1]:
                m[a[0]] = a[1]
    return m


def _publish(path, obj):
    """原子写 JSON (并发安全: 临时文件 + rename)。"""
    tmp = path + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as o:
        json.dump(obj, o, indent=2, sort_keys=True)
        o.write('\n')
    os.replace(tmp, path)


def full_bucket_search(args):
    return getattr(args, 'all_bucket_hits', False) or str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes')


def run_round1_query(python, buildtree_py, args, rep_fa, scandb, subdb_dir, exdb,
                     vog_faa, outdir, base, threads=1, batch_dir='', batch_query='',
                     batch_target='', vog_batch_tsv='',
                     subdb_batch_dir='', subdb_batch_query='', subdb_batch_target='',
                     merged_subdb_tsv=''):
    """对单个 query 跑 buildtree --round1 (子进程; 失败返回 False, 只告警)。
    batch_dir/batch_query/batch_target: 复用 ex_step2 的共享 EX 批搜索 (跳过 124 桶逐桶)。"""
    cmd = [python, buildtree_py, '-q', rep_fa, '-db', scandb,
           '-o', outdir, '--round1', '--round1-out', outdir,
           '-sst', str(getattr(args, 'sst', 'diamond') or 'diamond'), '-th', str(threads),
           '-ev', str(getattr(args, 'evalue', 1e-5))]
    if getattr(args, 'bucket_workers', None):
        cmd.extend(['--bucket-workers', str(args.bucket_workers)])
    from caller_steps import homolog_sampling_args
    cmd += homolog_sampling_args(args)
    # Custom rank caps need the lineage of hits that carry only a taxid.
    caps = (getattr(args, 'py', 100), getattr(args, 'cs', 50), getattr(args, 'sf', 10))
    if caps != (100, 50, 10) and getattr(args, 'db', None):
        taxdump = os.path.join(args.db, 'routinedatabase', 'taxdump')
        if os.path.isdir(taxdump):
            cmd += ['-taxdump', taxdump]
    if subdb_dir and os.path.isfile(os.path.join(subdb_dir, 'subdb_list.txt')):
        cmd += ['-subdb', subdb_dir]
    if exdb and os.path.isfile(os.path.join(exdb, 'subdb_list.txt')):
        cmd += ['-exdb', exdb]
    if vog_faa and os.path.isfile(vog_faa):
        cmd += ['--vog-faa', vog_faa]
    if vog_batch_tsv and os.path.isfile(vog_batch_tsv):
        cmd += ['--vog-batch-tsv', vog_batch_tsv]
    if batch_dir and batch_query and batch_target:
        cmd += ['--batch-exdb-dir', batch_dir, '--ex-batch-query', batch_query,
                '--ex-batch-target', batch_target]
    if subdb_batch_dir and subdb_batch_query and subdb_batch_target:
        cmd += ['--batch-subdb-dir', subdb_batch_dir, '--subdb-batch-query', subdb_batch_query,
                '--subdb-batch-target', subdb_batch_target]
    if merged_subdb_tsv and os.path.isfile(merged_subdb_tsv):
        cmd += ['--merged-subdb-tsv', merged_subdb_tsv]
    config = getattr(args, 'early_gate_configs', {}).get(os.path.basename(rep_fa))
    if full_bucket_search(args):
        cmd.append('--all-bucket-hits')
    if config:
        cmd += ['--early-gate-config', json.dumps(config)]
    log_path = base + '.round1.command.log'
    with open(log_path, 'a') as log:
        log.write(json.dumps({'command': cmd}) + '\n')
        log.flush()
        from caller_steps import _storage_lock_fds
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, timeout=7200,
                            pass_fds=_storage_lock_fds)
    if rc.returncode != 0:
        raise RuntimeError('Round1 query failed (exit %d): %s; log=%s'
                           % (rc.returncode, rep_fa, log_path))
    return True


def read_selected_fasta(path, nids):
    """Return the first matching record per ID, in FASTA order."""
    wanted = set(nids)
    records = {}
    opener = gzip.open if path.endswith('.gz') else open
    nid = None
    with opener(path, 'rt') as source:
        for line in source:
            if line.startswith('>'):
                if nid is not None:
                    records[nid] = (len(records), header, ''.join(parts))
                    wanted.remove(nid)
                    if not wanted:
                        break
                header = line.rstrip('\n')
                tokens = header[1:].split(None, 1)
                nid = tokens[0] if tokens and tokens[0] in wanted else None
                if nid is not None:
                    parts = []
            elif nid is not None:
                parts.append(line.strip())
        else:
            if nid is not None:
                records[nid] = (len(records), header, ''.join(parts))
    return records


def collect_pool(reps_info, out_faa, threads=1):
    """Scan each requested source once, then replay the original selection order."""
    requests = {}
    selections = []
    for _, main, _, ex, bucket_map, vog, main_path, exdb, vog_path in reps_info:
        if main:
            requests.setdefault(main_path, set()).update(main)
        by_bucket = {}
        for nid in ex:
            bucket = bucket_map.get(nid)
            if bucket:
                path = os.path.join(exdb, 'sub_%s.faa' % bucket)
                by_bucket.setdefault(path, set()).add(nid)
        available = {}
        for path, nids in by_bucket.items():
            if os.path.isfile(path):
                available[path] = nids
                requests.setdefault(path, set()).update(nids)
        if vog:
            requests.setdefault(vog_path, set()).update(vog)
        selections.append((main_path, main, available, vog_path, vog))

    def scan(path):
        return read_selected_fasta(path, requests[path])

    if threads > 1 and len(requests) > 1:
        with ThreadPoolExecutor(max_workers=min(threads, len(requests))) as pool:
            records = dict(zip(requests, pool.map(scan, requests)))
    else:
        records = {path: scan(path) for path in requests}

    seen = set()
    counts = {'hmm': 0, 'ex': 0, 'vog': 0}
    with open(out_faa, 'w') as out:
        def emit(tag, record):
            if record is None:
                return
            _, header, seq = record
            digest = sha256_bytes(seq.encode())
            if digest not in seen:
                seen.add(digest)
                counts[tag] += 1
                out.write(header + '\n' + seq + '\n')

        for main_path, main, buckets, vog_path, vog in selections:
            for nid in main:
                emit('hmm', records[main_path].get(nid))
            for path, nids in buckets.items():
                # EX emitted selected records in FASTA order within each bucket.
                matches = (records[path][nid] for nid in nids if nid in records[path])
                for record in sorted(matches):
                    emit('ex', record)
            for nid in vog:
                emit('vog', records[vog_path].get(nid))
    return len(seen), counts


def build_round2(out_faa, sst='diamond', threads=1):
    """makedb (diamond) → round2.faa.dmnd。返回 (rc, dmnd_path)。"""
    if os.path.getsize(out_faa) == 0:
        return False, ''
    import importlib.util
    bt_path = os.path.join(BASE_DIR, 'blocks', 'buildtree')
    from importlib.machinery import SourceFileLoader
    try:
        mod = SourceFileLoader('buildtree_mod', bt_path).load_module()
    except SystemExit as exc:
        raise RuntimeError('Cannot load buildtree for round2 indexing: ' + str(bt_path)) from exc
    dmnd = out_faa + '.dmnd'
    try:
        from caller_steps import run
        command = [mod.find_tool('diamond'), 'makedb', '--in', out_faa, '-d', dmnd,
                   '--threads', str(max(1, int(threads)))]
        run(command)
        if not os.path.isfile(dmnd):
            raise RuntimeError('round2 makedb returned success without index: ' + repr(command))
        return True, dmnd
    except SystemExit as exc:
        raise RuntimeError('round2 makedb failed exit=%s command=%r; native stderr is preserved in the job log' % (exc.code, command)) from exc



def fingerprint_of(args, group_rep_list):
    """case 不变指纹: 数据库签名 + qid sha + 树参数 + 组内 rep 集合。"""
    import importlib.util
    ex2_path = os.path.join(BASE_DIR, 'lib', 'ex_step2.py')
    from importlib.machinery import SourceFileLoader
    try:
        mod = SourceFileLoader('ex_step2_mod', ex2_path).load_module()
    except SystemExit:
        return None
    sig = mod.dataset_signature(args.db, mod.ex_families_search_dir(args.db)
                                if hasattr(mod, 'ex_families_search_dir') else '',
                                (getattr(args, 'sst', 'diamond') or 'diamond').lower(),
                                BASE_DIR)
    qid_sha = mod._sha(args.qid_file) if hasattr(mod, '_sha') else sha256_file(args.qid_file)
    tp = {k: getattr(args, k, None) for k in ('align', 'tbt', 'tt', 'py', 'cs', 'sf')}
    fp = {'database': sig, 'query_annotations_sha256': qid_sha,
          'tree_parameters': tp, 'reps': sorted(group_rep_list)}
    return hashlib.sha256(json.dumps(fp, sort_keys=True).encode()).hexdigest(), fp


def prepare_member_ex_batches(args, groups, my_gids, filesdir, groups_dir,
                              exdb, root, buildtree, run, ex2):
    """Adapt HOG pairs to EX per-query triples, in a separate case namespace.

    Each member has its OWN token; HOG source IDs are retained. Only this
    case's fully built HOG sources are inspected. Never write Step2 receipts.
    """
    import copy
    query_groups = []
    keys = []
    core_bypass_reps = set(getattr(args, 'core_bypass_reps', None) or ())
    for gid in my_gids:
        _hog, members = groups[gid]
        for member in members:
            if member in core_bypass_reps:
                continue
            if member in getattr(args,"flank_ids", ()) and args.sst != "mmseqs":continue
            key = (gid, member)
            if key in keys:
                raise ValueError('Duplicate round1 member identity: %r' % (key,))
            query_groups.append((member, [member], gid))
            keys.append(key)
    if not keys:
        return {}
    scoped = copy.copy(args)
    scoped.workdir = os.path.join(args.workdir, '.round1_ex_batches',
                                 'case%d' % (getattr(args, 'case_id', 0) or 0))
    scoped.all_bucket_hits = full_bucket_search(args)
    if scoped.all_bucket_hits:
        scoped.workdir = os.path.join(scoped.workdir, 'all-hits')
    os.makedirs(scoped.workdir, exist_ok=True)
    lookup = ex2.prepare(scoped, query_groups, list(range(len(keys))),
                         filesdir, groups_dir, exdb, root, buildtree, run,
                         threads=max(1, int(getattr(args, 'th', 1))))
    engine = (getattr(args, 'sst', 'diamond') or 'diamond').lower()
    if engine in ('diamond', 'auto') and os.path.isfile(os.path.join(exdb, 'subdb_list.txt')):
        if set(lookup) != set(range(len(keys))):
            raise RuntimeError('Incomplete round1 member EX batch lookup')
    return {keys[i]: value for i, value in lookup.items()}


def prepare(args, groups, my_gids, round1_out):
    """组级第一轮批处理: 每 rep 跑 --round1 → 收集 → 去重 → makedb → receipt。

    返回 {gid: round2_dmnd} 供 buildtree 第二轮使用。
    先跑 ex_step2 的共享 EX 批搜索 (124 桶只搜一次), round1 的 EX 管线复用批结果。
    """
    from importlib.machinery import SourceFileLoader
    bt_path = os.path.join(BASE_DIR, 'blocks', 'buildtree')
    python = sys.executable
    groups_dir = args.scandb_dir if hasattr(args, 'scandb_dir') else os.path.join(args.workdir, 'groups')
    exdb = ex_families_dir(args.db)
    vog_faa = vog_library(args.db)
    receipts = {}
    only = getattr(args, 'prefilter_only', False)
    if only or getattr(args, 'representative_round1', False):
        import caller_steps as cs
        groups = list(groups)
        for gid in my_gids:
            subgroups, _ = cs.read_groups_tsv(os.path.join(groups_dir, 'g%d' % gid, 'groups.tsv'))
            groups[gid] = groups[gid][0], [rep for rep, members, src in subgroups]
    # ---- 共享 EX 批 (case_ex_lookup 优先; 否则退回单组 ex_step2.prepare) ----
    ex_batch_lookup = {}
    case_ex = getattr(args, 'case_ex_lookup', None)
    core_bypass_reps = set(getattr(args, 'core_bypass_reps', None) or ())
    if case_ex is not None:
        for gid in my_gids:
            for member in groups[gid][1]:
                if member in core_bypass_reps:
                    continue
                if member in getattr(args, 'flank_ids', ()) and args.sst != 'mmseqs':
                    continue
                if member not in case_ex:
                    raise RuntimeError('Missing case EX batch entry for ' + str(member))
                batch_dir, token = case_ex[member][:2]
                ex_batch_lookup[(gid, member)] = (batch_dir, token)
    else:
        try:
            ex2_path = os.path.join(BASE_DIR, 'lib', 'ex_step2.py')
            ex2 = SourceFileLoader('ex_step2_mod', ex2_path).load_module()
            from caller_steps import block as _block, run as _run
            fd = os.path.join(args.workdir, 'filesdir')
            ex_batch_lookup = prepare_member_ex_batches(
                args, groups, my_gids, fd, groups_dir, exdb, BASE_DIR,
                _block('buildtree'), _run, ex2)
        except Exception as exc:
            raise RuntimeError('Round1 EX batching failed; do not silently change timing path') from exc
    for gid in my_gids:
        rep = groups[gid][0]
        members = groups[gid][1]
        # 组内查询 = 该 subgroup 的成员 (每个成员一个 query 基因)
        scandb = os.path.join(groups_dir, 'g%d' % gid, 'search_db.faa')
        if not os.path.isfile(scandb):
            raise FileNotFoundError(scandb)
        subdb_dir = os.path.join(groups_dir, 'g%d' % gid, 'subdb')
        outdir = os.path.join(round1_out, 'g%d' % gid)
        os.makedirs(outdir, exist_ok=True)
        round2_dir = os.path.join(groups_dir, 'g%d' % gid, 'round2')
        os.makedirs(round2_dir, exist_ok=True)
        round2_faa = os.path.join(round2_dir, 'round2.faa')
        round2_dmnd = round2_faa + '.dmnd'
        # 组级锁: 多 case 同组并发时只一个进程建库, 其余等它完成后直接用
        lock_path = os.path.join(round2_dir, '.build.lock')
        lock = open(lock_path, 'a')
        fcntl.flock(lock, fcntl.LOCK_EX)
        if os.path.isfile(round2_dmnd) and not getattr(args, 'force', False):
            fcntl.flock(lock, fcntl.LOCK_UN)
            lock.close()
            if full_bucket_search(args) and not os.path.isfile(os.path.join(round2_dir, 'all-bucket-hits.json')):
                raise RuntimeError('Cached round2 database lacks full-bucket evidence: ' + round2_dir)
            receipts[gid] = round2_dmnd
            continue
        policy_receipt = os.path.join(round2_dir, 'all-bucket-hits.json')
        if os.path.exists(policy_receipt):
            os.unlink(policy_receipt)
        decisions = {}
        args.early_gate_configs = {}
        core_bypass_members = getattr(args, 'core_bypass_members', None) or {}
        grouped = []
        if str(getattr(args, 'prefilter', 'off')).lower() in ('on', '1', 'true', 'yes'):
            import caller_steps as cs
            import early_prefilter
            rows = {r[0]:r for r in cs.read_qid(args.qid_file)}
            effective_min_rank = getattr(args, 'pfminrank', None)
            if effective_min_rank is None and getattr(args, 'mode_tag', '') == 'multigenomes':
                effective_min_rank = 'phylum'
            grouped, _ = cs.read_groups_tsv(os.path.join(groups_dir,'g%d' % gid,'groups.tsv'))
            cohort_lca_taxid = getattr(args, 'cohort_lca_taxid', None)
            cohort_taxids = getattr(args, 'cohort_distinct_taxids', None) or set()
            dual_core_nids = getattr(args, 'dual_scope_core_nids', None) or frozenset()
            eff_pfskip_for_family = args.pfskip
            if args.pfskip == -1 and cohort_lca_taxid and cohort_taxids:
                import dual_scope
                if dual_scope.is_multispecies_noncore_subgroup(members, rows, cohort_taxids, dual_core_nids):
                    eff_pfskip_for_family = int(cohort_lca_taxid)
            for representative, subgroup, _ in grouped:
                if representative in core_bypass_reps:
                    decisions[representative] = early_prefilter.make_core_bypass_record(
                        representative, members=core_bypass_members.get(representative, subgroup)
                    )
                    continue
                if any(len(rows[n]) > 9 and rows[n][9] == 'FLANKING' for n in subgroup):
                    continue
                args.early_gate_configs[representative] = dict(
                    db=args.db, cache=os.path.join(getattr(args,'prefilter_workdir',args.workdir),'taxonomy-cache'),
                    thresholds=[args.pfhu,args.pfai,args.pfchs], rank=args.pfrank,
                    boundary=args.pft, skip=eff_pfskip_for_family, sole=len(members)==1,
                    main_is_ex=bool(exdb and os.path.realpath(subdb_dir)==os.path.realpath(exdb)),
                    delta=getattr(args,'pdelta',None), delta_n=getattr(args,'pdelta_n',3),
                    min_rank=effective_min_rank)
        active_members = [m for m in members if m not in core_bypass_reps]
        reps_info = []
        budget = max(1, getattr(args, 'th', 1))
        jobs = max(1, min(max(1, len(active_members)), getattr(args, 'round1_jobs', 1), budget))
        # Spend spare slots on independent buckets even when a unit has just one representative.
        search_args_base = copy.copy(args)
        search_args_base.bucket_workers = budget // jobs
        tool_threads = min(getattr(args, 'search_threads', budget), budget // jobs)
        case_vog_map = getattr(args, 'case_vog_lookup', None) or {}
        case_main_map = getattr(args, 'case_main_lookup', None) or {}
        case_merged_main_map = getattr(args, 'case_merged_main_lookup', None) or {}
        def search(rep_name):
            rep_fa = os.path.join(args.workdir, 'filesdir', rep_name)
            if not os.path.isfile(rep_fa):
                raise FileNotFoundError(rep_fa)
            base = os.path.join(outdir, rep_name)
            batch_dir = batch_query = batch_target = ''
            if (gid, rep_name) in ex_batch_lookup:
                batch_dir, batch_query = ex_batch_lookup[(gid, rep_name)]
                batch_target = exdb
            s_bdir = s_bquery = s_btarget = ''
            if rep_name in case_main_map:
                cand_bdir, cand_tok, cand_target = case_main_map[rep_name]
                if os.path.isdir(subdb_dir) and os.path.realpath(subdb_dir) == os.path.realpath(cand_target):
                    s_bdir, s_bquery, s_btarget = cand_bdir, cand_tok, subdb_dir
            m_subdb_tsv = ''
            if rep_name in case_merged_main_map:
                cand_tsv, cand_target = case_merged_main_map[rep_name]
                if os.path.isdir(subdb_dir) and os.path.realpath(subdb_dir) == os.path.realpath(cand_target):
                    m_subdb_tsv = cand_tsv
            search_args = search_args_base
            if rep_name in getattr(args,"flank_ids", ()) and args.sst != "mmseqs":
                search_args = copy.copy(search_args_base)
                search_args.sst = "mmseqs"
            ok = run_round1_query(python, bt_path, search_args, rep_fa, scandb, subdb_dir,
                                  exdb, vog_faa, outdir, base,
                                  threads=tool_threads,
                                  batch_dir=batch_dir, batch_query=batch_query,
                                  batch_target=batch_target,
                                  vog_batch_tsv=case_vog_map.get(rep_name, ''),
                                  subdb_batch_dir=s_bdir, subdb_batch_query=s_bquery,
                                  subdb_batch_target=s_btarget,
                                  merged_subdb_tsv=m_subdb_tsv)
            if not ok:
                raise RuntimeError('Round1 query did not complete: ' + rep_fa)
            if rep_name in args.early_gate_configs:
                with open(base + '.gate.json') as stream:
                    gate = json.load(stream)
            else:
                gate = None
            if getattr(args, 'first_round_archive', None) and (only or (gate and gate['decision'] == 'pass')):
                import prefilter_archive
                prefilter_archive.save(args.first_round_archive, base, rep_name, gate,
                    ex_expected=os.path.isfile(os.path.join(exdb, 'subdb_list.txt')),
                    main_is_ex=os.path.realpath(subdb_dir) == os.path.realpath(exdb))
            hmm_nids = load_nids(base + '.round1.hmm.nids')
            hmm_bm = load_bucket_map(base + '.round1.hmm.buckets.tsv')
            ex_nids = load_nids(base + '.round1.ex.nids')
            ex_bm = load_bucket_map(base + '.round1.ex.buckets.tsv')
            vog_nids = load_nids(base + '.round1.vog.nids')
            return rep_name, gate, (rep_name, hmm_nids, hmm_bm, ex_nids, ex_bm, vog_nids,
                              scandb, exdb, vog_faa)
        if active_members:
            with ExitStack() as stack:
                run_many = stack.enter_context(ThreadPoolExecutor(jobs)).map if jobs > 1 else map
                for name, gate, pool_input in run_many(search, active_members):
                    if gate is not None:
                        decisions[name] = gate
                    if pool_input is not None:
                        reps_info.append(pool_input)
        if only:
            from prefilter_archive import freeze_pool
            n_written, _ = collect_pool(reps_info, round2_faa, threads=budget)
            if not n_written and any(info[1] or info[3] or info[5] for info in reps_info):
                raise RuntimeError('Selected round1 IDs yielded no candidate sequences')
            freeze_pool(args.first_round_archive, round2_faa, n_written)
            fcntl.flock(lock, fcntl.LOCK_UN)
            lock.close()
            continue
        if args.early_gate_configs or decisions:
            _publish(os.path.join(round2_dir, 'early-gates.json'), decisions)
            if grouped and all(r in decisions and decisions[r]['decision']=='reject' for r, _, _ in grouped):
                fcntl.flock(lock, fcntl.LOCK_UN)
                lock.close()
                print('[round1_pool] all representatives rejected before pool extraction')
                continue
        n_written, src = collect_pool(reps_info, round2_faa,
                                      threads=max(1, int(getattr(args, 'th', 1) or 1)))
        if n_written == 0:
            selected = sum(len(info[1]) + len(info[3]) + len(info[5]) for info in reps_info)
            if selected:
                raise RuntimeError('Round1 selected %d IDs but extracted no sequences for g%d'
                                   % (selected, gid))
            # Native downstream already falls back to its normal search when
            # no round2 database exists. Preserve that path; do not fake an index
            # or classify a search failure as a biological zero.
            with open(os.path.join(round2_dir, 'round2.empty.json'), 'w') as out:
                json.dump({'status': 'all_queries_succeeded_no_selected_sequences',
                           'gid': gid, 'queries': list(members), 'selected_ids': 0,
                           'sequence_count': 0, 'round2_faa_sha256': sha256_file(round2_faa)}, out)
            fcntl.flock(lock, fcntl.LOCK_UN)
            lock.close()
            print('[round1_pool] g%d: no selected sequences; no round2 index built' % gid)
            continue
        if getattr(args, 'pool_quality', None):
            import protein_quality
            if args.pool_quality != protein_quality.POLICY:
                raise ValueError('Unknown flank pool quality policy')
            quality = protein_quality.filter_pool(round2_faa, gid, members)
            if quality and quality['status'] == 'unassessed':
                fcntl.flock(lock, fcntl.LOCK_UN)
                lock.close()
                print('[round1_pool] g%d: all selected sequences excluded by QC; flank UNASSESSED' % gid)
                continue
        ok_dmnd, dmnd = build_round2(round2_faa, getattr(args, 'sst', 'diamond'),
                                     threads=max(1, int(getattr(args, 'th', 1) or 1)))
        if ok_dmnd and full_bucket_search(args):
            _publish(policy_receipt, {'all_bucket_hits': True})
        fcntl.flock(lock, fcntl.LOCK_UN)
        lock.close()
        if ok_dmnd:
            receipts[gid] = dmnd
            print('[round1_pool] g%d: %d seqs (hmm=%d ex=%d vog=%d) -> %s'
                  % (gid, n_written, src['hmm'], src['ex'], src['vog'], dmnd))
        else:
            raise RuntimeError('round2 makedb failed for g%d (%d seqs); inspect native job stderr' % (gid, n_written))
    return receipts


def ex_families_dir(db):
    import importlib.util
    p = os.path.join(BASE_DIR, 'lib', 'ex_families.py')
    from importlib.machinery import SourceFileLoader
    try:
        mod = SourceFileLoader('ex_fam_mod', p).load_module()
        return mod.search_dir(db)
    except SystemExit:
        return os.path.join(db, 'exclude', 'subdb')


def vog_library(db):
    """VOG 全病毒库 = routinedatabase/vog 下的合并序列; 若已有 vog.faa.dmnd 用之。"""
    candidates = [os.path.join(db, 'routinedatabase', 'vog', 'vog.faa'),
                  os.path.join(db, 'exclude', 'vog.faa'),
                  os.path.join(db, 'routinedatabase', 'vog', 'viruses.faa')]
    for c in candidates:
        if os.path.isfile(c):
            return c
    return ''



def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('-w', '--workdir', required=True)
    ap.add_argument('-gid', type=int, required=True, help='HOG 组 id (g<gid>)')
    ap.add_argument('-db', '--database', required=True)
    ap.add_argument('-exdb', default='', help='EX 分桶目录 (exclude/subdb)')
    ap.add_argument('-vog-faa', default='', help='VOG 全病毒合并库 FASTA')
    ap.add_argument('-out', default='', help='round2 输出目录 (默认组目录/round2)')
    ap.add_argument('-sst', default='diamond')
    ap.add_argument('-force', action='store_true')
    args = ap.parse_args(argv)

    groups_dir = os.path.join(args.workdir, 'groups')
    out = args.out or os.path.join(groups_dir, 'g%d' % args.gid, 'round2')
    os.makedirs(out, exist_ok=True)
    faa = os.path.join(out, 'round2.faa')
    if os.path.isfile(faa) and not args.force:
        print('[round1_pool] %s exists (use -force to rebuild)' % faa)
        return 0
    print('[round1_pool] skeleton ready: gid=%d out=%s' % (args.gid, out))
    return 0


if __name__ == '__main__':
    sys.exit(main())
