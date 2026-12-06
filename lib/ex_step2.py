"""Step2 EX scheduling for already selected subgroup representatives.

Tree ownership is independent of search scheduling. MMseqs searches with each
representative's buildtree worker. DIAMOND workers cooperate over phylum buckets
in bounded batches, and each tree consumes its own query's complete results.
"""
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

BATCH_SIZE = 256


def _sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for data in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(data)
    return h.hexdigest()


def _publish(path, value):
    path = Path(path)
    fd, temp = tempfile.mkstemp(prefix=path.name + '.tmp.', dir=str(path.parent))
    try:
        with os.fdopen(fd, 'w') as stream:
            json.dump(value, stream, sort_keys=True, indent=2)
            stream.write('\n')
        os.replace(temp, path)
    finally:
        if os.path.exists(temp):
            os.unlink(temp)


def same_target(left, right):
    return bool(left and right and os.path.realpath(left) == os.path.realpath(right))


def _tool(engine, root):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lib"))
    from vendor_tools import find_tool as bundled_tool
    return bundled_tool(engine, root=root)


def dataset_signature(db, exdb, engine, root):
    """Immutable manifest + native index identity; avoid reading GB target files."""
    path = Path(db) / 'ex_dataset_manifest.json'
    result = {'database': os.path.realpath(db), 'exdb': os.path.realpath(exdb),
              'engine': engine, 'evalue': 1e-5, 'cap': 'min(max(50,N//10),10000)',
              'diamond_sensitivity': 'sensitive', 'mmseqs_prefilter_mode': 1,
              'scheduling_version': 2, 'batch_size': BATCH_SIZE}
    if path.exists():
        data = json.loads(path.read_text())
        if data.get('status') != 'complete' or not (Path(db) / 'READY').exists():
            raise RuntimeError('EX database build is not complete: ' + str(db))
        result['dataset_manifest_sha256'] = _sha(path)
    listing = Path(exdb) / 'subdb_list.txt'
    if not listing.is_file():
        if path.exists():
            raise FileNotFoundError('Completed EX dataset is missing its bucket list: ' + str(listing))
        result['bucket_list'] = None
    else:
        result['bucket_list'] = _sha(listing)
        entries = [line.split('\t') for line in listing.read_text().splitlines() if line.strip()]
        if not entries or any(len(row) != 2 or int(row[1]) < 0 for row in entries):
            raise ValueError('Invalid EX bucket list: ' + str(listing))
        counts = {row[0]: int(row[1]) for row in entries}
        if len(counts) != len(entries):
            raise ValueError('Duplicate EX buckets: ' + str(listing))
        if path.exists() and counts != {row['bucket']: row['representatives'] for row in data['buckets']}:
            raise ValueError('EX buckets differ from the completed dataset manifest')
        buckets = list(counts)
        result['files'] = []
        for bucket in buckets:
            prefix = Path(exdb) / ('sub_' + bucket + '.faa')
            required = [prefix]
            if engine == 'diamond':
                required.append(Path(str(prefix) + '.dmnd'))
            elif engine == 'mmseqs' and any(prefix.parent.glob(prefix.name + '.mmseqs*')):
                # A FASTA-only bucket is indexed in private scratch by buildtree.
                required.extend(Path(str(prefix) + suffix) for suffix in ['.mmseqs.dbtype', '.mmseqs.index'])
            for f in required:
                if not f.is_file():
                    raise FileNotFoundError('Incomplete EX target: ' + str(f))
            # Include every native index component, including numbered MMseqs data
            # shards and header files. Original legacy libraries lack a manifest.
            suffix = '.dmnd' if engine == 'diamond' else ('.mmseqs*' if engine == 'mmseqs' else '.p*')
            files = [prefix] + sorted(prefix.parent.glob(prefix.name + suffix))
            for f in files:
                if f.is_file():
                    s = f.stat()
                    result['files'].append([f.name, s.st_size, s.st_mtime_ns])
    tool = _tool(engine, root)
    version_command = [tool, '-version'] if engine == 'blastp' else [tool, 'version']
    version = subprocess.check_output(version_command, stderr=subprocess.STDOUT, text=True).strip()
    result['tool'] = {'path': os.path.realpath(tool), 'version': version, 'sha256': _sha(tool)}
    result['buildtree_sha256'] = _sha(Path(root) / 'blocks/buildtree')
    result['caller_sha256'] = _sha(Path(root) / 'lib/caller_steps.py')
    result['scheduler_sha256'] = _sha(__file__)
    result['batch_transaction_sha256'] = _sha(Path(root) / 'lib/ex_batch.py')
    return result


def representatives(groups, filesdir, groups_dir):
    result = []
    for gid, (rep, members, src) in enumerate(groups):
        path = Path(filesdir) / rep
        scandb = Path(groups_dir) / ('g%d' % src) / 'search_db.faa'
        if not path.is_file() or not scandb.is_file():
            raise FileNotFoundError('Missing step1 input for subgroup %d: %s / %s' % (gid, path, scandb))
        with path.open() as stream:
            header = stream.readline()
            if not header.startswith('>'):
                raise ValueError('Representative FASTA header missing: ' + str(path))
            lines = []
            for line in stream:
                if line.startswith('>'):
                    raise ValueError('Representative FASTA contains more than one query: ' + str(path))
                lines.append(''.join(line.split()))
        sequence = ''.join(lines)
        if not sequence:
            raise ValueError('Empty representative: ' + str(path))
        result.append({'gid': gid, 'rep': rep, 'members': members, 'src_hog_gid': src,
                       'token': 'Q%08d' % gid, 'sequence': sequence,
                       'header': header.strip(),
                       'sequence_sha256': hashlib.sha256(sequence.encode()).hexdigest(),
                       'scandb': str(scandb)})
    return result


def prepare(args, groups, my_gids, filesdir, groups_dir, exdb, root, buildtree, run, threads):
    engine = (getattr(args, 'sst', 'diamond') or 'diamond').lower()
    if engine == 'auto':
        engine = 'diamond'
    if engine not in ('diamond', 'mmseqs', 'blastp'):
        raise ValueError('Unsupported -sst: ' + engine)
    signature = dataset_signature(args.db, exdb, engine, root)
    all_hits = getattr(args, 'all_bucket_hits', False)
    if all_hits:
        signature['cap'] = 'all-bucket-targets'
        signature['evalue'] = float(getattr(args, 'evalue', 1e-5))
    reps = representatives(groups, filesdir, groups_dir)
    query_rows = [{k: v for k, v in r.items() if k not in ('sequence', 'scandb')} for r in reps]
    sources = []
    for scandb in sorted({r['scandb'] for r in reps}):
        p = Path(scandb)
        stat = p.stat()
        buckets = p.parent / 'subdb' / 'subdb_list.txt'
        sources.append({'path': os.path.realpath(p), 'size': stat.st_size,
                        'mtime_ns': stat.st_mtime_ns,
                        'bucket_list_sha256': _sha(buckets) if buckets.exists() else None})
    # 收据保留 representatives (inferHGT 的 Evidence 需要);
    # 指纹 = case 不变的部分 (representatives 不进指纹: singlegenome 分 case 后
    # 各 case 的 reps 子集不同, 会导致 receipt 误报 "parameters changed")
    execution = {'database': signature, 'representatives': query_rows,
                 'step1_sources': sources,
                 'query_annotations_sha256': _sha(args.qid_file),
                 'tree_parameters': {k: getattr(args, k, None) for k in ('align', 'tbt', 'tt', 'py', 'cs', 'sf')}}
    # 指纹 = 仅全局不变量 (分 case 后 representatives/step1_sources 均随 case 变化:
    # sources 受 -sss 清理影响, 二者都不进指纹)
    fp_input = {k: v for k, v in execution.items()
                if k not in ('representatives', 'step1_sources')}
    fingerprint = hashlib.sha256(json.dumps(fp_input, sort_keys=True).encode()).hexdigest()
    receipt = Path(args.workdir) / '.step2_inputs.json'
    with (Path(args.workdir) / '.step2_inputs.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if receipt.exists():
            old = json.loads(receipt.read_text())
            if old['fingerprint'] != fingerprint:
                diff = [k for k in fp_input
                        if old.get(k) != fp_input.get(k)]
                raise RuntimeError('Step2 database/query/engine/parameters changed (%s). Use a fresh workdir; cached trees cannot be reused.'
                                   % (', '.join(diff) or 'fingerprint-only'))
        else:
            if getattr(args, 'resume', False) and (any(Path(args.workdir).glob('bt_*/*.treefile'))
                    or any(Path(args.workdir).glob('bt_*/*_2refseq_hmm'))):
                raise RuntimeError('Existing step2 results lack an input signature. Use a fresh workdir for this database version.')
            _publish(receipt, {'fingerprint': fingerprint, **execution})
    if engine != 'diamond' or not (Path(exdb) / 'subdb_list.txt').is_file() or not my_gids:
        print('[step2] %s EX scheduling: each subgroup representative searches every EX bucket' % engine)
        return {}

    cache = Path(args.workdir) / '.exdb_step2' / fingerprint
    cache.mkdir(parents=True, exist_ok=True)
    _publish(cache / 'plan.json', {'fingerprint': fingerprint, 'engine': engine, 'batch_size': BATCH_SIZE,
                                 'query_count': len(reps), 'tree_ownership': 'subgroup representative',
                                 'search_ownership': 'cooperative phylum buckets within representative batches'})
    batches = [reps[i:i + BATCH_SIZE] for i in range(0, len(reps), BATCH_SIZE)]
    my_set = set(my_gids)
    lookup = {}
    # A case needs only batches containing its own representatives. Cases with
    # overlapping batches still share every bucket; unrelated batches must not
    # delay this case's trees or turn a single-case retry into a whole-run search.
    order = sorted({gid // BATCH_SIZE for gid in my_set})
    offset = ((getattr(args, 'case_id', 0) or 1) - 1) % max(1, len(order))
    order = order[offset:] + order[:offset]
    for i in order:
        chunk = batches[i]
        folder = cache / ('batch%05d' % i)
        folder.mkdir(exist_ok=True)
        query = folder / 'queries.faa'
        contents = ''.join('>%s\n%s\n' % (r['token'], r['sequence']) for r in chunk)
        with (folder / '.prepare.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if query.exists():
                if query.read_text() != contents:
                    raise RuntimeError('Cached query batch differs from its signature: ' + str(query))
            else:
                fd, temp = tempfile.mkstemp(prefix='queries.', dir=str(folder))
                with os.fdopen(fd, 'w') as stream:
                    stream.write(contents)
                os.replace(temp, query)
        cmd = [buildtree, '-q', str(query), '-db', chunk[0]['scandb'], '-o', str(folder),
               '-exdb', exdb, '-th', str(max(1, int(threads))), '-sst', 'diamond',
               '--batch-exdb-only', '--batch-exdb-shared', '--batch-exdb-dir', str(folder)]
        if all_hits:
            cmd += ['--all-bucket-hits', '-ev', str(signature['evalue'])]
        rc = run(cmd, allow_fail=True)
        if rc != 0:
            raise RuntimeError('Incomplete step2 DIAMOND EX batch %d, exit %d; no tree may consume partial hits' % (i, rc))
        for r in chunk:
            if r['gid'] in my_set:
                lookup[r['gid']] = (str(folder), r['token'])
    print('[step2] DIAMOND EX complete: %d owned representatives, %d required batches '
          'of %d; tree ownership unchanged' % (len(my_set), len(order), len(batches)))
    return lookup
