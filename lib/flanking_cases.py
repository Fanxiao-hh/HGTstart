#!/usr/bin/env python3
"""Independent flank-search cases; only the controller publishes shared results.

Enabled by HGTSTART_FLANK_CASES JSON in an allocated global annotation job.
Each case uses a frozen query identity and a new attempt directory. A successful
search with zero hits is recorded and reused; failure never becomes a no-hit.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time
import uuid

import case_pipeline as cp

ROOT = Path(__file__).resolve().parents[1]
SUFFIXES = ('_2refseq_merged', '_2refseq_quality.json')
POOL_TOOLS = ('blocks/buildhog', 'blocks/buildtree', 'lib/flanking_cases.py',
              'lib/flank_pool.py', 'lib/protein_quality.py', 'lib/round1_pool.py', 'lib/ex_step2.py', 'lib/caller_steps.py')


def sampling(args):
    return {k: getattr(args, k, default) for k, default in
            [('tt', None), ('py', 100), ('cs', 50), ('sf', 10)]}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def database_stamp(database):
    """Use immutable deployment metadata, not a recursive scan per case."""
    db = Path(database).resolve()
    rows = {}
    for name in ('READY', 'ex_dataset_manifest.json', 'subdb/subdb_list.txt',
                 'exclude/subdb/subdb_list.txt'):
        p = db / name
        if p.is_file():
            stat = p.stat()
            rows[name] = [stat.st_size, stat.st_mtime_ns, sha(p)]
    if not rows:
        raise ValueError('Database has no readiness/index manifest: ' + str(db))
    return {'path': str(db), 'metadata': rows}


def local_config(threads, raw=None, jobs=1, default_cases=494):
    """Portable explicit budget; scientific executables still resolve only in vendor.

    No scheduler commands, scheduler variables, or scheduler discovery are used.
    By default one worker uses the requested tool threads. An explicit local
    configuration can reserve more CPUs and run independent cases concurrently.
    """
    eff_cases = jobs if default_cases is None else default_cases
    c = json.loads(raw) if raw else dict(executor='local', threads=threads,
        max_slots=threads * jobs, jobs=jobs, cases=eff_cases, allocated_slots=threads * jobs,
        controller_slots=0, poll_seconds=.2)
    return validate_config(c)


def validate_config(config):
    c = dict(config)
    if c.get('executor', 'local') != 'local':
        raise ValueError('HGTstart case execution is internal; use an explicit local CPU budget')
    c['executor'] = 'local'
    for name in ('threads', 'max_slots', 'jobs', 'allocated_slots'):
        if type(c.get(name)) is not int or c[name] < 1:
            raise ValueError('positive integer required: ' + name)
    if c['threads'] > c['max_slots']:
        raise ValueError('worker exceeds local CPU budget')
    # Single-core execution time-shares controller/worker within one CPU. Larger
    # explicit allocations reserve one CPU for control/merging.
    controller = c.get('controller_slots', int(c['max_slots'] > c['threads']))
    if type(controller) is not int or controller < 0:
        raise ValueError('controller_slots must be a non-negative integer')
    needed = c['max_slots'] + controller
    if needed > c['allocated_slots']:
        raise ValueError('local workers plus controller exceed explicit allocation')
    available = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else (os.cpu_count() or 1)
    if c['allocated_slots'] > available:
        raise ValueError('explicit allocation exceeds available CPUs')
    return c


class SearchSupervisor(cp.Supervisor):
    def __init__(self, plan, config):
        self.config = validate_config(config)
        super().__init__(plan, executor='local', jobs=config['jobs'],
                         max_slots=config['max_slots'],
                         poll_seconds=config.get('poll_seconds', .2),
                         retry_failed=config.get('retry_failed', False))

    def run(self):
        try:
            return super().run()
        except BaseException:
            # Keep the parent's resource allocation while healthy siblings finish.
            # Never cancel workers or merge a partially successful batch.
            for process in self.processes.values():
                process.wait()
            raise


def seq_batch_token(sequence):
    return 'S_' + hashlib.sha256(sequence.encode()).hexdigest()[:24]


def _rewrite_tblout_query(src_path, dst_path, old_token, new_nid):
    pat = re.compile(r'^(\S+\s+\S+\s+)' + re.escape(old_token) + r'(?=\s)')
    with Path(src_path).open() as inp, Path(dst_path).open('w') as out:
        for line in inp:
            if line.startswith('#'):
                continue
            out.write(pat.sub(lambda m: m.group(1) + new_nid, line))


def _load_block_module(mod_name, block_path):
    import importlib.machinery
    import importlib.util
    loader = importlib.machinery.SourceFileLoader(mod_name, str(block_path))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


def _run_parallel_hmmscan(hmmscan_exe, eff_threads, pf_tbl, hmm_db, queries_faa, bdir, tag):
    seqs = []
    cur_h, cur_s = None, []
    with Path(queries_faa).open() as fh:
        for ln in fh:
            if ln.startswith('>'):
                if cur_h is not None:
                    seqs.append((cur_h, ''.join(cur_s)))
                cur_h, cur_s = ln, []
            else:
                cur_s.append(ln)
        if cur_h is not None:
            seqs.append((cur_h, ''.join(cur_s)))
    n_workers = min(max(1, eff_threads // 2), 32, max(1, len(seqs) // 16))
    if n_workers <= 1:
        subprocess.run(
            [hmmscan_exe, '--cpu', str(eff_threads), '--tblout', str(pf_tbl),
             '-o', '/dev/null', str(hmm_db), str(queries_faa)],
            check=True,
        )
        return
    cpu_per = max(1, eff_threads // n_workers)
    cdir = Path(bdir) / (f'.{tag}_chunks')
    cdir.mkdir(exist_ok=True)
    chunks = [seqs[i::n_workers] for i in range(n_workers) if seqs[i::n_workers]]
    def _worker(idx_chunk):
        idx, items = idx_chunk
        q_p = cdir / f'q_{idx}.faa'
        t_p = cdir / f't_{idx}.tblout'
        with q_p.open('w') as qf:
            for h, s in items:
                qf.write(h + s)
        subprocess.run(
            [hmmscan_exe, '--cpu', str(cpu_per), '--tblout', str(t_p),
             '-o', '/dev/null', str(hmm_db), str(q_p)],
            check=True,
        )
        return t_p
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=len(chunks)) as pool:
        tbls = list(pool.map(_worker, enumerate(chunks)))
    tmp_out = Path(str(pf_tbl) + '.tmp')
    with tmp_out.open('w') as out:
        for tp in tbls:
            with tp.open() as tf:
                for ln in tf:
                    if not ln.startswith('#'):
                        out.write(ln)
    os.replace(tmp_out, pf_tbl)
    shutil.rmtree(cdir, ignore_errors=True)


def prepare_shared_flank_batch(sequences_iter, database, searchtool, threads, batch_root):
    """Batch-run Pfam/vOG hmmscan + 124-bucket EX search + VOG search once across flank queries.

    Keyed by deduplicated sequence SHA256 (`S_<sha24>`) so cross-species and within-species
    queries share a single scan of Pfam.hmm, viruses.hmm, exclude/subdb, and vog.faa.
    Returns the completed shared batch directory path (str), or None when running against a
    synthetic/mock database lacking bundled vendor tools or real reference libraries.
    """
    if not (ROOT / 'vendor').exists():
        return None
    db_p = Path(database).resolve()
    pfam_hmm = db_p / 'routinedatabase/pfam/Pfam.hmm'
    vog_hmm = db_p / 'routinedatabase/vog/viruses.hmm'
    try:
        import ex_families
        exdb = Path(ex_families.search_dir(str(db_p)))
    except BaseException:
        exdb = db_p / 'exclude/subdb'
    has_pfam = pfam_hmm.is_file()
    has_ex = (exdb / 'subdb_list.txt').is_file()
    vog_faa = next((p for p in (
        db_p / 'routinedatabase/vog/vog.faa',
        db_p / 'exclude/vog.faa',
        db_p / 'routinedatabase/vog/viruses.faa',
    ) if p.is_file()), None)
    sst = (searchtool or 'mmseqs').lower()
    has_vog = vog_faa is not None and (sst == 'mmseqs' or Path(str(vog_faa) + '.dmnd').is_file())
    if not (has_pfam or has_ex):
        return None

    import protein_quality
    token_to_seq = {}
    for seq in sequences_iter:
        if not seq or protein_quality.reason(seq, homopolymer=True):
            continue
        tok = seq_batch_token(seq)
        token_to_seq[tok] = seq
    if not token_to_seq:
        return None

    eff_threads = max(1, int(threads or 1))
    sig_obj = {
        'schema': 1,
        'database': database_stamp(db_p),
        'searchtool': sst,
        'tokens': sorted(token_to_seq),
    }
    bkey = hashlib.sha256(json.dumps(sig_obj, sort_keys=True).encode()).hexdigest()[:24]
    bdir = Path(batch_root) / bkey
    bdir.mkdir(parents=True, exist_ok=True)
    comp_path = bdir / 'complete.json'
    if comp_path.is_file():
        return str(bdir)

    with (bdir / '.precompute.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if comp_path.is_file():
            return str(bdir)

        from vendor_tools import find_tool
        ordered_tokens = sorted(token_to_seq)
        queries_faa = bdir / 'queries.faa'
        if not queries_faa.is_file():
            qtmp = bdir / ('queries.faa.tmp.%d' % os.getpid())
            with qtmp.open('w') as qf:
                for tok in ordered_tokens:
                    qf.write('>%s\n%s\n' % (tok, token_to_seq[tok]))
            os.replace(qtmp, queries_faa)

        has_vogscan = False
        if has_pfam:
            pf_done = bdir / 'pfam.done'
            pf_dir = bdir / 'pfam'
            vs_dir = bdir / 'vogscan'
            if not pf_done.is_file():
                pf_dir.mkdir(exist_ok=True)
                hmmscan_exe = find_tool('hmmscan', root=str(ROOT))
                pf_tbl = bdir / 'pfam_batch.tblout'
                _run_parallel_hmmscan(hmmscan_exe, eff_threads, pf_tbl, pfam_hmm, queries_faa, bdir, 'pfam')
                pf_lines = {tok: [] for tok in ordered_tokens}
                with pf_tbl.open() as fh:
                    for ln in fh:
                        if ln.startswith('#'):
                            continue
                        fld = ln.split()
                        if len(fld) >= 3 and fld[2] in pf_lines:
                            pf_lines[fld[2]].append(ln)
                for tok in ordered_tokens:
                    (pf_dir / (tok + '.tblout')).write_text(''.join(pf_lines[tok]))

                if vog_hmm.is_file():
                    vs_dir.mkdir(exist_ok=True)
                    bh_mod = _load_block_module('_bh_precompute', ROOT / 'blocks/buildhog')
                    ga_p = str(db_p / 'idx/pfam_ga.tsv')
                    orphan_tokens = [
                        tok for tok in ordered_tokens
                        if not bh_mod.parse_pf_pool(str(pf_dir / (tok + '.tblout')), reps={tok}, ga_table=ga_p)
                    ]
                    vs_lines = {tok: [] for tok in ordered_tokens}
                    if orphan_tokens:
                        orphan_faa = bdir / 'orphan_queries.faa'
                        with orphan_faa.open('w') as ofh:
                            for tok in orphan_tokens:
                                ofh.write('>%s\n%s\n' % (tok, token_to_seq[tok]))
                        vs_tbl = bdir / 'vogscan_batch.tblout'
                        _run_parallel_hmmscan(hmmscan_exe, eff_threads, vs_tbl, vog_hmm, orphan_faa, bdir, 'vog')
                        with vs_tbl.open() as vfh:
                            for ln in vfh:
                                if ln.startswith('#'):
                                    continue
                                fld = ln.split()
                                if len(fld) >= 3 and fld[2] in vs_lines:
                                    vs_lines[fld[2]].append(ln)
                    for tok in ordered_tokens:
                        (vs_dir / (tok + '.tblout')).write_text(''.join(vs_lines[tok]))
                pf_done.write_text('DONE\n')
            has_vogscan = vog_hmm.is_file() and (bdir / 'vogscan').is_dir()

        if has_ex:
            ex_done = bdir / 'ex.done'
            ex_dir = bdir / 'ex_batch'
            if not ex_done.is_file():
                ex_dir.mkdir(exist_ok=True)
                empty_faa = bdir / 'empty.faa'
                empty_faa.write_text('')
                subprocess.run(
                    [sys.executable, str(ROOT / 'blocks/buildtree'),
                     '-q', str(queries_faa), '-db', str(empty_faa),
                     '-o', str(ex_dir), '-exdb', str(exdb),
                     '-th', str(eff_threads), '-sst', sst,
                     '--batch-exdb-only', '--batch-exdb-dir', str(ex_dir)],
                    check=True,
                )
                ex_done.write_text('DONE\n')

        if has_vog:
            vog_done = bdir / 'vog.done'
            vog_dir = bdir / 'vog'
            if not vog_done.is_file():
                vog_dir.mkdir(exist_ok=True)
                bt_mod = _load_block_module('_bt_precompute', ROOT / 'blocks/buildtree')
                vog_raw = bdir / 'vog_raw.tsv'
                if sst == 'mmseqs':
                    vog_tdb = bt_mod.vog_mmseqs_index(str(vog_faa), eff_threads)
                    bt_mod.run_mmseqs(str(queries_faa), vog_tdb, str(vog_raw),
                                      str(bdir / 'vog_mmseqs_tmp'), eff_threads, 10000, 1e-5)
                    shutil.rmtree(bdir / 'vog_mmseqs_tmp', ignore_errors=True)
                else:
                    bt_mod.run_diamond(str(queries_faa), str(vog_faa) + '.dmnd', str(vog_raw),
                                       eff_threads, 10000, 1e-5)
                vog_lines = {tok: [] for tok in ordered_tokens}
                if vog_raw.is_file():
                    with vog_raw.open() as rfh:
                        for ln in rfh:
                            if ln.strip():
                                qtok = ln.split('\t', 1)[0]
                                if qtok in vog_lines:
                                    vog_lines[qtok].append(ln)
                    vog_raw.unlink()
                for tok in ordered_tokens:
                    (vog_dir / (tok + '.tsv')).write_text(''.join(vog_lines[tok]))
                vog_done.write_text('DONE\n')

        cp.save(comp_path, {
            'status': 'DONE',
            'tokens': len(ordered_tokens),
            'has_pfam': has_pfam,
            'has_vogscan': has_vogscan,
            'has_ex': has_ex,
            'has_vog': has_vog,
        })
    return str(bdir)


def run_case(manifest_path, cid):
    manifest_path = Path(manifest_path)
    m = cp.load(manifest_path)
    if not 1 <= cid <= len(m['queries']):
        raise ValueError('case ID outside manifest')
    if database_stamp(m['database']['path']) != m['database']:
        raise ValueError('Database metadata changed after case preparation')
    for rel, digest in m['tools'].items():
        if sha(ROOT / rel) != digest:
            raise ValueError('Code changed after case preparation: ' + rel)
    query = m['queries'][cid - 1]
    batch = manifest_path.parent
    # Do not reuse incomplete search output. Every retry keeps its predecessor.
    attempt = batch / ('case%d' % cid) / uuid.uuid4().hex
    attempt.mkdir(parents=True)
    seq = attempt / query['nid']
    seq.write_text('>%s %s\n%s\n' % (query['nid'], query['protein_id'], query['sequence']))
    (attempt / 'filesdir').mkdir()
    (attempt / 'filesdir' / query['nid']).symlink_to(seq)
    scandb = attempt / 'groups/g0'
    scandb.mkdir(parents=True)
    (scandb / 'groups.tsv').write_text('0\t%s\t%s\n' % (query['nid'], query['nid']))
    out = attempt / 'search'
    bh = [sys.executable, str(ROOT / 'blocks/buildhog'), '-q', str(seq),
          '-hog', query['nid'], '-db', m['database']['path'], '-o', str(scandb),
          '-th', str(m['threads']), '-sst', m['searchtool']]
    bt = [sys.executable, str(ROOT / 'blocks/buildtree'), '-q', str(seq),
          '-db', str(scandb / 'search_db.faa'), '-o', str(out),
          '-th', str(m['threads']), '--search-only', '-sst', m['searchtool']]
    receipt = {'case_id': cid, 'query': query, 'attempt': str(attempt),
               'manifest_sha256': sha(manifest_path), 'status': 'FAILED', 'started': cp.now()}
    try:
        import protein_quality
        why = protein_quality.reason(query['sequence'], homopolymer=True)
        commands = []
        if why:
            outcome = dict(mode='quality_unassessed', quality=dict(status='unassessed',
                policy=protein_quality.POLICY, reason='query_quality_exclusion',
                excluded=[protein_quality.record(query['nid'], query['sequence'], why)]))
        else:
            pool_kwargs = {}
            precomp_meta_p = batch / '.shared_precompute.json'
            if precomp_meta_p.is_file():
                precomp_dir = Path(cp.load(precomp_meta_p).get('shared_batch_dir', ''))
                comp_p = precomp_dir / 'complete.json'
                if comp_p.is_file():
                    comp_meta = cp.load(comp_p)
                    tok = seq_batch_token(query['sequence'])
                    if comp_meta.get('has_pfam') and (precomp_dir / 'pfam' / (tok + '.tblout')).is_file():
                        _rewrite_tblout_query(
                            precomp_dir / 'pfam' / (tok + '.tblout'),
                            scandb / 'hmmscan.tblout', tok, query['nid'],
                        )
                        bh.append('--skip-hmmscan')
                    if comp_meta.get('has_vogscan') and (precomp_dir / 'vogscan' / (tok + '.tblout')).is_file():
                        _rewrite_tblout_query(
                            precomp_dir / 'vogscan' / (tok + '.tblout'),
                            scandb / 'vogscan.tblout', tok, query['nid'],
                        )
                        bh.append('--skip-vogscan')
                    if comp_meta.get('has_ex') and (precomp_dir / 'ex_batch').is_dir():
                        pool_kwargs['case_ex_lookup'] = {query['nid']: (str(precomp_dir / 'ex_batch'), tok)}
                    if comp_meta.get('has_vog') and (precomp_dir / 'vog' / (tok + '.tsv')).is_file():
                        pool_kwargs['case_vog_lookup'] = {query['nid']: str(precomp_dir / 'vog' / (tok + '.tsv'))}
            subprocess.run(bh, check=True)
            commands.append(bh)
            import flank_pool
            outcome = flank_pool.prepare(attempt, query['nid'], m['database']['path'],
                                         m['threads'], m['searchtool'], m['sampling'],
                                         **pool_kwargs)
        merged = out / (query['nid'] + '_2refseq_merged')
        if outcome['mode'] in ('empty', 'quality_unassessed'):
            out.mkdir()
            merged.touch()
        else:
            db = outcome['database']
            bt += ['-round2-db', db, '-round2-faa', db.removesuffix('.dmnd')]
            subprocess.run(bt, check=True)
            commands.append(bt)
        if outcome.get('quality'):
            cp.save(out / (query['nid'] + '_2refseq_quality.json'), outcome['quality'])
        if not merged.is_file():
            raise ValueError('Successful command without required round-two search output')
        outputs = {}
        for suffix in SUFFIXES:
            p = out / (query['nid'] + suffix)
            outputs[suffix] = (dict(path=str(p), bytes=p.stat().st_size, sha256=sha(p))
                               if p.is_file() else None)
        # All retained outputs live in search/, outside this private input pool.
        for name in ('groups', '.round1', '.round1_ex_batches'):
            directory = attempt / name
            if directory.is_dir():
                shutil.rmtree(directory)
        receipt.update(status='DONE', commands=commands, pool_mode=outcome['mode'], outputs=outputs)
    except BaseException as exc:
        receipt['error'] = '%s: %s' % (type(exc).__name__, exc)
        raise
    finally:
        receipt['finished'] = cp.now()
        cp.save(attempt / 'result.json', receipt)
        cp.save(batch / ('case%d.result.json' % cid), receipt)
    marker = batch / '.progress/step4' / ('case%d' % cid)
    marker.parent.mkdir(parents=True, exist_ok=True)
    marker.write_text('DONE\n')


def verify_case(mpath, query, cid):
    record = cp.load(mpath.parent / ('case%d.result.json' % cid))
    if (record.get('status') != 'DONE' or record.get('case_id') != cid or
            record.get('query') != query or record.get('manifest_sha256') != sha(mpath)):
        raise ValueError('Invalid flank completion receipt for case %d' % cid)
    for item in record['outputs'].values():
        if item is not None:
            p = Path(item['path'])
            if p.stat().st_size != item['bytes'] or sha(p) != item['sha256']:
                raise ValueError('Changed flank output: ' + str(p))
    return record


def run_search_cases(args, flanking, sequences, config, shared_batch_dir=None):
    c = validate_config(config)
    queries = []
    seen = set()
    for protein, nid, relation in flanking:
        if nid in seen:
            continue
        seen.add(nid)
        queries.append(dict(protein_id=protein, nid=nid, relation=relation,
                            sequence=sequences[nid], proteome=os.path.realpath(args.file),
                            taxid=str(args.taxid)))
    m = dict(version=2, sampling=sampling(args), queries=queries, database=database_stamp(args.database),
             threads=c['threads'], searchtool=args.searchtool,
             tools={name: sha(ROOT / name) for name in
                    POOL_TOOLS})
    parent = Path(args.workdir) / '.flanking_cases'
    parent.mkdir(exist_ok=True)
    with (parent / 'publish.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        batch = parent / cp.fingerprint(m)[:24]
        batch.mkdir(exist_ok=True)
        mpath = batch / 'manifest.json'
        if mpath.exists():
            if cp.load(mpath) != m:
                raise ValueError('Flank manifest collision or corruption')
        else:
            cp.save(mpath, m)
        files = Path(args.workdir) / 'filesdir'
        before_path = batch / 'publish_before.json'
        if not before_path.exists():
            cp.save(before_path, {q['nid'] + suffix: (sha(files / (q['nid'] + suffix))
                     if (files / (q['nid'] + suffix)).is_file() else None)
                     for q in queries for suffix in SUFFIXES})
        before = cp.load(before_path)
        if queries:
            eff_shared = shared_batch_dir
            if not eff_shared:
                eff_shared = prepare_shared_flank_batch(
                    [q['sequence'] for q in queries],
                    args.database,
                    args.searchtool,
                    c['max_slots'],
                    parent / '.shared_batches',
                )
            if eff_shared:
                cp.save(batch / '.shared_precompute.json', {'shared_batch_dir': str(eff_shared)})
            plan = dict(version=1, mode='flanking', cwd=str(ROOT), workdir=str(batch),
                        case_n=len(queries), slots=c['threads'], python=sys.executable,
                        runner=str(ROOT / 'lib/case_pipeline.py'),
                        phases=[dict(step='4', sharded=True, count=len(queries),
                                     command=[sys.executable, str(ROOT / 'lib/flanking_cases.py'),
                                              '--worker', str(mpath)])])
            SearchSupervisor(plan, c).run()
        records = [verify_case(mpath, q, i + 1) for i, q in enumerate(queries)]
        # Validate every case before importing any output. A zero-byte or absent
        # result is different from a failed search and is retained in the receipt.
        staged = batch / 'publish_staging'
        backup = batch / 'pre_publish_backup'
        staged.mkdir(exist_ok=True)
        backup.mkdir(exist_ok=True)
        for record in records:
            for suffix, item in record['outputs'].items():
                target = files / (record['query']['nid'] + suffix)
                current = sha(target) if target.is_file() else None
                expected = item['sha256'] if item is not None else None
                if current not in (before[target.name], expected):
                    raise ValueError('Flank result changed concurrently: ' + str(target))
                if current is not None and current != expected:
                    preserved = backup / target.name
                    if preserved.exists():
                        if sha(preserved) != current:
                            raise ValueError('Conflicting publication backup')
                    else:
                        shutil.copy2(target, preserved)
                        if sha(preserved) != current:
                            raise ValueError('Backup checksum mismatch')
                if item is not None:
                    shutil.copy2(item['path'], staged / target.name)
                    if sha(staged / target.name) != expected:
                        raise ValueError('Copy checksum mismatch')
        for record in records:
            for suffix, item in record['outputs'].items():
                target = files / (record['query']['nid'] + suffix)
                if item is not None:
                    os.replace(staged / target.name, target)
                elif target.exists():
                    # Only this query's superseded output, already checksum
                    # verified in pre_publish_backup, is retired from lookup.
                    if sha(backup / target.name) != before[target.name]:
                        raise ValueError('Missing preserved original output')
                    target.unlink()
        summary = dict(status='DONE', cases=len(queries), manifest=str(mpath),
                       manifest_sha256=sha(mpath), completed=cp.now(), config=c,
                       results=[dict(case_id=r['case_id'], nid=r['query']['nid'], outputs=r['outputs'])
                                for r in records])
        cp.save(batch / 'published.json', summary)
        cp.save(files / 'flanking_cases_latest.json', summary)
        return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--worker', required=True)
    p.add_argument('--case-id', type=int, required=True)
    a = p.parse_args()
    run_case(a.worker, a.case_id)


if __name__ == '__main__':
    main()
