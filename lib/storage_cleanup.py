"""Conservative reclamation of completed pipeline workers' disposable files.

Receipts record durable outputs before cleanup becomes eligible. Advisory locks
keep cleanup out of a step while any worker of that step is running. Receipts do
not authorize deletion after an output has disappeared or changed.
"""
import contextlib
import fcntl
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile


def _root(workdir):
    return os.path.join(workdir, '.cleanup')


@contextlib.contextmanager
def step_lock(workdir, step, exclusive=False):
    os.makedirs(_root(workdir), exist_ok=True)
    with open(os.path.join(_root(workdir), 'step%d.lock' % step), 'a') as stream:
        operation = fcntl.LOCK_EX | fcntl.LOCK_NB if exclusive else fcntl.LOCK_SH
        try:
            fcntl.flock(stream, operation)
        except BlockingIOError:
            yield False
            return
        try:
            yield True
        finally:
            fcntl.flock(stream, fcntl.LOCK_UN)


def _safe_path(workdir, relative):
    if not isinstance(relative, str) or os.path.isabs(relative):
        return None
    parts = relative.split('/')
    if any(part in ('', '.', '..') for part in parts):
        return None
    path = os.path.join(workdir, *parts)
    current = workdir
    for part in parts:
        current = os.path.join(current, part)
        if os.path.islink(current):
            return None
    return path


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def proof(workdir, path):
    relative = os.path.relpath(path, workdir)
    if _safe_path(workdir, relative) is None or not os.path.isfile(path):
        raise OSError('Output is absent or not an ordinary pipeline file: %s' % path)
    return {'path': relative, 'sha256': digest(path)}


def _write_json(path, value):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fd, temp = tempfile.mkstemp(prefix='.writing-', dir=os.path.dirname(path))
    try:
        with os.fdopen(fd, 'w') as stream:
            json.dump(value, stream, sort_keys=True)
            stream.write('\n')
        os.replace(temp, path)
    finally:
        if os.path.exists(temp):
            os.remove(temp)


def _read_json(path, default):
    try:
        with open(path) as stream:
            return json.load(stream)
    except (OSError, ValueError):
        return default


def receipt_path(workdir, step, tag):
    return os.path.join(_root(workdir), 'step%d' % step, tag + '.json')


# -sss 增益计划·第三步: -sst mmseqs 模式专属产物的可删模式。
# 聚类中间物由 step0 (--clust hog+mmseqs) 写入、step1 构建 scandb 时消费完毕;
# mmseqs 桶库家族 (.mmseqs.dbtype/.index/...) 仅在"非活动引擎"时登记进收据。
# 5b: search_db.faa 的引擎索引族 (孤儿索引) 一律可删 (resolve_db_for_engine
# 可从 .faa 本体按引擎重建); .faa 本体保留 (step2 的 -db 输入 + makedb 重建源)。
_MMSEQS_CLUST_ARTIFACTS = (
    re.compile(r'groups/g[0-9]+/\.mmtmp'),
    re.compile(r'groups/g[0-9]+/clust_all_seqs\.fasta'),
    re.compile(r'groups/g[0-9]+/clust_cluster\.tsv'),
    re.compile(r'groups/g[0-9]+/clust_rep_seq\.fasta'),
    re.compile(r'groups/g[0-9]+/mmseqs_map\.tsv'),
)
_MMSEQS_DB_FAMILY = re.compile(
    r'groups/g[0-9]+/(subdb|round2)/[^/]+\.mmseqs[^/]*')
_SEARCHDB_FAMILY = (
    re.compile(r'groups/g[0-9]+/search_db\.faa\.(phr|pin|psq|pdb|pot|ptf|pto|dmnd)(\.\d+)?'),
    re.compile(r'groups/g[0-9]+/search_db\.faa\.mmseqs[^/]*'),
)


def _is_mmseqs_artifact(relative):
    """分类: 'tmpdir' (rmtree) / 'file' (remove) / None (不是可删产物)。"""
    if any(pat.fullmatch(relative) for pat in _MMSEQS_CLUST_ARTIFACTS):
        return 'tmpdir' if relative.endswith('/.mmtmp') else 'file'
    if _MMSEQS_DB_FAMILY.fullmatch(relative):
        return 'file'
    if any(pat.fullmatch(relative) for pat in _SEARCHDB_FAMILY):
        return 'file'
    return None


def invalidate(workdir, step, tag):
    try:
        os.remove(receipt_path(workdir, step, tag))
    except FileNotFoundError:
        pass


def record(workdir, step, tag, entries):
    """Write only after this worker's outputs, including ID maps, are committed."""
    _write_json(receipt_path(workdir, step, tag), {'version': 1, 'entries': entries})


def target(workdir, path, outputs, mapping=()):
    relative = os.path.relpath(path, workdir)
    if _safe_path(workdir, relative) is None:
        raise OSError('Cleanup target traverses a symbolic link: %s' % path)
    stat = os.stat(path)
    return {'path': relative, 'inode': stat.st_ino, 'device': stat.st_dev,
            'outputs': outputs, 'mapping': list(mapping)}


def _io_workers(workers=None):
    if workers is not None:
        return min(max(1, int(workers)), 32)
    return min(max(1, os.cpu_count() or 1), 16)


def proof_many(workdir, paths, workers=None, ignore_errors=False):
    """Compute SHA256 proofs concurrently across unique ordinary pipeline files."""
    unique_paths = list(dict.fromkeys(paths))
    if not unique_paths:
        return {}
    eff_workers = _io_workers(workers)

    def _one(p):
        try:
            return p, proof(workdir, p)
        except OSError:
            if ignore_errors:
                return p, None
            raise

    if eff_workers > 1 and len(unique_paths) >= 8:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=eff_workers) as pool:
            pairs = list(pool.map(_one, unique_paths))
    else:
        pairs = [_one(p) for p in unique_paths]
    return {p: item for p, item in pairs if item is not None}


def record_collation(workdir, moves, workers=None):
    """Record source fingerprints and final destinations after collation succeeds."""
    if not moves:
        return
    path = os.path.join(_root(workdir), 'collated.json')
    ledger = _read_json(path, {})
    dedup_moves = {}
    for source, source_proof, destination in moves:
        dedup_moves[source] = (source_proof, destination)

    reusable_dests = {}
    need_hash = []
    seen_need = set()
    for source_proof, destination in dedup_moves.values():
        rel_dest = os.path.relpath(destination, workdir)
        if (isinstance(source_proof, dict)
                and source_proof.get('path') == rel_dest
                and source_proof.get('sha256')
                and _safe_path(workdir, rel_dest) is not None
                and os.path.isfile(destination)):
            reusable_dests[destination] = {'path': rel_dest, 'sha256': source_proof['sha256']}
        elif destination not in seen_need:
            seen_need.add(destination)
            need_hash.append(destination)

    hashed_dests = proof_many(workdir, need_hash, workers=workers, ignore_errors=False) if need_hash else {}
    for source, (source_proof, destination) in dedup_moves.items():
        out_proof = reusable_dests.get(destination) or hashed_dests[destination]
        ledger[source] = {'source_sha256': source_proof['sha256'], 'output': out_proof}
    _write_json(path, ledger)


def _output_available(workdir, item, ledger):
    if not isinstance(item, dict):
        return False
    path = _safe_path(workdir, item.get('path'))
    if path and os.path.isfile(path):
        return digest(path) == item.get('sha256')
    moved = ledger.get(item.get('path'), {})
    if moved.get('source_sha256') != item.get('sha256'):
        return False
    final = moved.get('output', {})
    path = _safe_path(workdir, final.get('path'))
    return bool(path and os.path.isfile(path) and digest(path) == final.get('sha256'))


def output_available(workdir, item):
    return _output_available(workdir, item, _read_json(os.path.join(_root(workdir), 'collated.json'), {}))


def cleanup_step(workdir, step, status):
    """Called under an exclusive step lock; delete only allowed, proven targets."""
    folder = os.path.join(_root(workdir), 'step%d' % step)
    if not os.path.isdir(folder):
        return 0
    ledger = _read_json(os.path.join(_root(workdir), 'collated.json'), {})
    mapping = None
    removed = 0
    for name in sorted(os.listdir(folder)):
        match = re.fullmatch(r'(all|case[1-9][0-9]*)\.json', name)
        if not match or status(match.group(1)) != 'DONE':
            continue
        receipt = _read_json(os.path.join(folder, name), {})
        if receipt.get('version') != 1:
            continue
        for entry in receipt.get('entries', []):
            relative = entry.get('path', '')
            if step == 1:
                tag = match.group(1)
                allowed = {'groups/hmmscan_%s.tblout.log' % tag}
                if tag != 'all':
                    allowed.add('groups/hmmscan_%s.faa' % tag)
                # 两轮门禁: 第一轮(round1 池)完成后该组 scandb 即可回收
                if re.fullmatch(r'groups/g[0-9]+/subdb', relative) \
                        or re.fullmatch(r'groups/g[0-9]+/search_db.faa', relative) \
                        or re.fullmatch(r'\.round1/g[0-9]+', relative) \
                        or _is_mmseqs_artifact(relative):
                    allowed.add(relative)
                if relative not in allowed:
                    continue
                candidates = [relative]
            elif step == 2:
                if not (re.fullmatch(r'bt_[0-9]+', relative)
                        or re.fullmatch(r'groups/g[0-9]+/subdb', relative)
                        or re.fullmatch(r'groups/g[0-9]+/round2', relative)
                        or re.fullmatch(r'\.round1/g[0-9]+', relative)
                        or _is_mmseqs_artifact(relative)):
                    continue
                candidates = [relative, '_run/' + relative]
            else:  # step 3: only this case's regenerable blast/alignment dirs.
                # 保留集 (换 -cutoff 重跑 step3 所需): .caseN/ 碎片、treedir.caseN 树与
                # info/candidates、filesdir/ top-10 证据、收据、groups.tsv、ID 表。
                if not (re.fullmatch(r'\.case[1-9][0-9]*/blastdir', relative)
                        or re.fullmatch(r'\.case[1-9][0-9]*/alignmentdir', relative)
                        or re.fullmatch(r'blastdir\.case[1-9][0-9]*', relative)
                        or re.fullmatch(r'alignmentdir\.case[1-9][0-9]*', relative)):
                    continue
                candidates = [relative]
            try:
                targets = []
                for candidate in candidates:
                    path = _safe_path(workdir, candidate)
                    if not path or not os.path.exists(path):
                        continue
                    # 文件: inode 仅作历史记录 (重生成换新 inode 不挡清理, 修改 35)。
                    # 目录: inode 必须匹配 — 路径被整体替换成别的目录时绝不 rmtree
                    # (rmtree 不可恢复, 真正授权仍由 outputs sha256 + mapping 兜底)。
                    if os.path.isdir(path) and entry.get('inode') is not None:
                        stat = os.stat(path)
                        if (stat.st_ino, stat.st_dev) != (entry.get('inode'), entry.get('device')):
                            continue
                    targets.append(path)
                if not targets:
                    continue
                outputs = entry.get('outputs', [])
                if not outputs or not all(_output_available(workdir, item, ledger) for item in outputs):
                    continue
                if entry.get('mapping'):
                    if mapping is None:
                        mapping = set()
                        with open(os.path.join(workdir, 'Database_sequences_id.txt')) as stream:
                            for line in stream:
                                fields = line.rstrip('\n').split('\t')
                                if len(fields) >= 2:
                                    mapping.add(tuple(fields[:2]))
                    if not all(tuple(pair) in mapping for pair in entry['mapping']):
                        continue
                for path in targets:
                    kind = _is_mmseqs_artifact(relative)
                    if kind == 'tmpdir' and os.path.isdir(path):
                        shutil.rmtree(path)
                    elif os.path.isfile(path):
                        os.remove(path)
                    elif step in (2, 3) and os.path.isdir(path):
                        shutil.rmtree(path)
                    else:
                        continue
                    removed += 1
            except OSError as exc:
                print('[WARN] -sss: could not reclaim %s: %s' % (relative, exc), file=sys.stderr)
    return removed
