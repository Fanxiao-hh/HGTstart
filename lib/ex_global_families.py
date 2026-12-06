"""Audited cross-bucket EX families, joined to existing Step2 evidence.

No searches, tree inference, scheduler submissions, or changes to query grouping.
Native HOG and similarity-family evidence remain separate.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import struct
import sys
import tempfile
import threading

REGISTRY = 'ex_global_family_registry.json'
POLICY = {'version': 1, 'identity': 0.3, 'query_coverage': 0.3,
          'subject_coverage': 0.3, 'evalue': 1e-5, 'ranking': 'maximum_bitscore_ties_preserved'}
COLUMNS = ['QueryID', 'GeneName', 'Shortname', 'HOG', 'EXFamilyID', 'FamilyID',
           'FamilySource', 'EXFamilyStatus', 'EXEvidence', 'SearchedQueryID',
           'EXFamilyCandidates', 'BestHitIDs', 'BestBitscore', 'EvidenceFile']
NA = ('', 'NA', 'N/A', '-', '.', 'None', None)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':')).encode()


def checked(path, expected):
    b = Path(path).read_bytes()
    if len(b) != expected['bytes'] or sha(b) != expected['sha256']:
        raise ValueError('EX family artifact checksum mismatch: ' + str(path))
    return b


def configured(db):
    return bool(db and (Path(db) / REGISTRY).is_file())


class Catalog:
    def __init__(self, db):
        self.db = Path(db).resolve()
        self.registry = json.loads((self.db / REGISTRY).read_text())
        if self.registry.get('schema') != 1:
            raise ValueError('Unsupported global EX family registry')
        self.root = (self.db / self.registry['root']).resolve()
        self.report = json.loads(checked(self.root / 'final_report.json', self.registry['report']))
        self.source_bytes = (self.db / 'ex_dataset_manifest.json').read_bytes()
        self.source_sha = sha(self.source_bytes)
        if (self.report['status'] != 'COMPLETE' or
                self.report['source_manifest_sha256'] != self.source_sha or
                self.source_sha != self.registry['source_manifest_sha256']):
            raise ValueError('Global EX family database identity mismatch')
        done = json.loads((self.root / 'run.done.json').read_text())
        if done['report'] != self.registry['report'] or done['families'] != self.report['families']:
            raise ValueError('Global EX family completion receipt mismatch')
        self.source = json.loads(self.source_bytes)
        self.mapping = {r['bucket']: r for r in self.report['mapping']}
        self.indices = self.registry['bucket_indices']
        if (set(self.mapping) != set(self.indices) or
                set(self.mapping) != {r['bucket'] for r in self.source['buckets']} or
                len(set(self.indices.values())) != len(self.indices)):
            raise ValueError('Global EX family bucket coverage mismatch')
        self.reverse = {v: k for k, v in self.indices.items()}
        self.arrays = {}
        self.lock = threading.Lock()

    def lookup(self, nid, bucket=None):
        # Transport namespace is defined by the immutable source dataset.
        m = re.fullmatch(r'n_20261031(\d{3})(\d{9})@@(\d+)', nid)
        if not m:
            raise ValueError('Unsupported EX transport ID: ' + nid)
        index, raw = int(m[1]), int(m[2])
        found = self.reverse.get(index)
        if found is None or (bucket is not None and bucket != found):
            raise ValueError('EX hit bucket/ID mismatch: ' + nid)
        with self.lock:
            if found not in self.arrays:
                info = self.mapping[found]['files']['raw_to_family.u32']
                self.arrays[found] = checked(self.root / 'mapping' / found / 'raw_to_family.u32', info)
            data = self.arrays[found]
        if raw * 4 + 4 > len(data):
            raise ValueError('EX raw ordinal out of range: ' + nid)
        number = struct.unpack_from('<I', data, raw * 4)[0]
        if not 1 <= number <= self.report['families']:
            raise ValueError('EX ID was removed or has no audited family: ' + nid)
        return self.report['family_prefix'] + ('%09d' % number)


def qid_rows(workdir):
    data = (Path(workdir) / 'Query_sequences_id.txt').read_bytes()
    rows = [r.split('\t') for r in data.decode().splitlines() if r and not r.startswith('#')]
    if any(len(r) < 8 for r in rows) or len({r[0] for r in rows}) != len(rows):
        raise ValueError('Invalid or duplicated query identity rows')
    return data, {r[0]: r for r in rows}


def sequence(path):
    p = Path(path)
    if not p.is_file() and p.parent.name == 'filesdir':
        alt = p.parent.parent / '_run' / p.name
        if alt.is_file():
            p = alt
    lines = p.read_text().splitlines()
    if not lines or not lines[0].startswith('>') or any(r.startswith('>') for r in lines[1:]):
        raise ValueError('Expected one query FASTA: ' + str(path))
    return lines[0][1:].split()[0], ''.join(''.join(r.split()) for r in lines[1:])


class UnsupportedExEngineError(ValueError):
    """Raised when an EX engine/scheduling cache (e.g. blastp) lacks batch receipts."""


class ExCacheCleanedError(FileNotFoundError):
    """Raised when Step 1 `-sss` already reclaimed `.exdb_step2` batch inputs."""


def validate_ex_db(db):
    """EX 批次收据的引擎/调度版本门禁 (-sss 增益计划·第三步)。

    diamond 与 mmseqs 收据均可 (ex_step2 已按引擎校验 DB 文件族);
    blastp 尚未接入 EX 收据链路, 抛出 UnsupportedExEngineError (ValueError 子类),
    以便独立校验保持拒绝、而 Step 2 inference_hook 可安全降级填 EXFamilyStatus='NA'。
    """
    if db.get('engine') not in ('diamond', 'mmseqs') or db.get('scheduling_version') != 2:
        raise UnsupportedExEngineError(
            'EX family backfill requires verified diamond/mmseqs batch receipts; '
            'this engine/cache is unsupported')


class Evidence:
    def __init__(self, workdir, catalog, round1_scope=None, case_batch_scope=None):
        self.w = Path(workdir).resolve()
        self.catalog = catalog
        self.qid_bytes, self.rows = qid_rows(self.w)
        if case_batch_scope is not None:
            namespace = Path(case_batch_scope).resolve()
            prep_qid = namespace.parents[1] / 'prepared/Query_sequences_id.txt'
            if not prep_qid.is_file():
                prep_qid = namespace.parents[2] / 'prepared/Query_sequences_id.txt'
            expected_qid_bytes = prep_qid.read_bytes()
        else:
            namespace = self.w if round1_scope is None else Path(round1_scope).resolve()
            round1_root = (self.w / '.round1_ex_batches').resolve()
            if round1_scope is not None and round1_root not in namespace.parents:
                raise ValueError('Round1 evidence namespace outside workdir')
            expected_qid_bytes = self.qid_bytes
        self.receipt = json.loads((namespace / '.step2_inputs.json').read_text())
        value = dict(self.receipt)
        fingerprint = value.pop('fingerprint')
        check_value = {k: v for k, v in value.items()
                       if k not in ('representatives', 'step1_sources')}
        if sha(json.dumps(check_value, sort_keys=True).encode()) != fingerprint:
            raise ValueError('Step2 input receipt fingerprint mismatch')
        if sha(expected_qid_bytes) != value['query_annotations_sha256']:
            raise ValueError('Query identities changed since Step2')
        db = value['database']
        if db.get('dataset_manifest_sha256') != catalog.source_sha:
            raise ValueError('Step2 used a different EX database')
        validate_ex_db(db)
        listing = catalog.db / 'exclude/subdb/subdb_list.txt'
        if sha(listing.read_bytes()) != db['bucket_list']:
            raise ValueError('Step2 bucket listing changed')
        # Do not compare caller/buildtree hashes with today\'s postprocessing code.
        # The recorded search version remains bound to the immutable fingerprint.
        for name, size, mtime in db['files']:
            st = (catalog.db / 'exclude/subdb' / name).stat()
            if st.st_size != size or st.st_mtime_ns != mtime:
                raise ValueError('EX search target changed since Step2: ' + name)
        self.fingerprint = fingerprint
        self.cache = namespace / '.exdb_step2' / fingerprint
        self.reps = value['representatives']
        plan_file = self.cache / 'plan.json'
        self.unbatched_mmseqs = (db.get('engine') == 'mmseqs' and not plan_file.is_file())
        if not self.unbatched_mmseqs:
            if not plan_file.is_file():
                raise ExCacheCleanedError(str(plan_file))
            plan = json.loads(plan_file.read_text())
            if plan['fingerprint'] != fingerprint or plan['query_count'] != len(self.reps) or plan['batch_size'] != db['batch_size']:
                raise ValueError('EX cache plan differs from Step2 receipt')
        self.batch_size = db['batch_size']
        self.route = {}
        if case_batch_scope is not None:
            pointer = json.loads((self.w / '.ex_case_batch.json').read_text())
            qmap = pointer['queries']
            for q, idx in qmap.items():
                rep = self.reps[idx]
                if rep['gid'] != idx or rep['rep'] != q or rep['token'] != 'Q%08d' % idx or q not in self.rows:
                    raise ValueError('Case EX batch member identity mismatch: ' + q)
                self.route[q] = idx
            groups = [r.split('\t') for r in (self.w / 'groups/groups.tsv').read_text().splitlines() if r]
            for group in groups:
                if len(group) >= 3 and group[1] in self.route:
                    for m in group[2].split(','):
                        if m in self.rows:
                            self.route.setdefault(m, self.route[group[1]])
            for q, r in self.rows.items():
                if q not in self.route and len(r) > 9 and r[9] == 'FLANKING':
                    self.route[q] = ('unbatched_flank', q)
            return
        groups = [r.split('\t') for r in (self.w / 'groups/groups.tsv').read_text().splitlines() if r]
        if round1_scope is not None:
            membership = {}
            for group in groups:
                if len(group) < 4:
                    raise ValueError('Invalid current subgroup routing')
                for q in group[2].split(','):
                    if q in membership:
                        raise ValueError('Ambiguous current subgroup routing')
                    membership[q] = int(group[3])
            for i, rep in enumerate(self.reps):
                q = rep['rep']
                if (rep['gid'] != i or rep['token'] != 'Q%08d' % i or
                        rep['members'] != [q] or q not in self.rows or
                        membership.get(q) != rep['src_hog_gid'] or q in self.route):
                    raise ValueError('Round1 member/source identity mismatch')
                self.route[q] = ('unbatched_flank', q) if self.unbatched_mmseqs else i
            for group in groups:
                if group[1] in self.route:
                    for m in group[2].split(','):
                        if m in self.rows:
                            self.route.setdefault(m, self.route[group[1]])
            for q, r in self.rows.items():
                if q not in self.route and len(r) > 9 and r[9] == 'FLANKING':
                    self.route[q] = ('unbatched_flank', q)
        else:
            if len(groups) != len(self.reps):
                raise ValueError('Subgroup count changed since Step2')
            for i, (rep, group) in enumerate(zip(self.reps, groups)):
                if (rep['gid'] != i or rep['token'] != 'Q%08d' % i or len(group) < 4 or
                        group[1] != rep['rep'] or group[2].split(',') != rep['members'] or
                        int(group[3]) != rep['src_hog_gid']):
                    raise ValueError('Subgroup routing changed since Step2')
                for q in rep['members']:
                    if q in self.route or q not in self.rows:
                        raise ValueError('Ambiguous or missing query route: ' + q)
                    self.route[q] = i
            for q, r in self.rows.items():
                if q not in self.route and len(r) > 9 and r[9] == 'FLANKING':
                    self.route[q] = ('unbatched_flank', q)
    def search(self, gid):
        if isinstance(gid, tuple) and gid[0] == 'unbatched_flank':
            q = gid[1]
            _, seq = sequence(self.w / 'filesdir' / q)
            return {'gid': -1, 'representative': q, 'sequence_sha256': sha(seq.encode()),
                    'status': 'not_available', 'families': [], 'best_hits': [],
                    'hit_count': 0, 'eligible_hit_count': 0, 'best_bitscore': None, 'buckets': []}
        rep = self.reps[gid]
        head, seq = sequence(self.w / 'filesdir' / rep['rep'])
        if head != rep['header'].lstrip('>').split()[0] or sha(seq.encode()) != rep['sequence_sha256']:
            raise ValueError('Representative sequence changed: ' + rep['rep'])
        batch = self.cache / ('batch%05d' % (gid // self.batch_size))
        qfaa = batch / 'queries.faa'
        found = None
        if qfaa.is_file():
            # Validate the actual batch sequence for this token when queries.faa is still on disk.
            found = {}
            token = None
            for line in qfaa.read_text().splitlines():
                if line.startswith('>'):
                    token = line[1:].split()[0]
                    if token in found:
                        raise ValueError('Duplicate batch query token')
                    found[token] = ''
                elif token is not None:
                    found[token] += ''.join(line.split())
            if found.get(rep['token']) != seq:
                raise ValueError('Cached query sequence differs from Step2 identity')
        receipts, best, best_score, count, eligible = [], [], None, 0, 0
        for bucket in sorted(self.catalog.mapping):
            folder = batch / '.bucket_results' / bucket
            comp_file = folder / 'complete.json'
            t = rep['token']
            hit_file = folder / 'hits' / (t + '.tsv')
            if found is None and (not comp_file.is_file() or not hit_file.is_file()):
                # Step 1 `-sss` reclaimed `.exdb_step2` batch files; degrade gracefully without crashing Step 2.
                return {'gid': gid, 'representative': rep['rep'], 'sequence_sha256': rep['sequence_sha256'],
                        'status': 'NA', 'families': [], 'best_hits': [],
                        'hit_count': 0, 'eligible_hit_count': 0, 'best_bitscore': None, 'buckets': []}
            b = comp_file.read_bytes()
            done = json.loads(b)
            if done.get('schema') != 2:
                raise ValueError('Incomplete EX bucket transaction: ' + str(folder))
            if found is not None:
                if set(done['query_sizes']) != set(found) or set(done['query_sha256']) != set(found):
                    raise ValueError('Incomplete EX bucket transaction: ' + str(folder))
            elif t not in done.get('query_sizes', {}) or t not in done.get('query_sha256', {}):
                raise ValueError('Incomplete EX bucket transaction: ' + str(folder))
            data = checked(hit_file,
                           {'bytes': done['query_sizes'][t], 'sha256': done['query_sha256'][t]})
            receipts.append({'bucket': bucket, 'receipt_sha256': sha(b), 'hit_sha256': sha(data), 'bytes': len(data)})
            for line in data.decode().splitlines():
                f = line.split('\t')
                if len(f) != 8 or f[0] != t:
                    raise ValueError('Unexpected EX hit columns/query: ' + str(folder))
                qlen, slen, ident, length, ev, score = map(float, [f[1], f[3], f[4], f[5], f[6], f[7]])
                if not all(math.isfinite(x) for x in (qlen, slen, ident, length, ev, score)) or min(qlen, slen) <= 0 or qlen != len(seq):
                    raise ValueError('Invalid EX search metrics')
                count += 1
                if not (ident >= 100 * POLICY['identity'] and length / qlen >= POLICY['query_coverage'] and
                        length / slen >= POLICY['subject_coverage'] and 0 <= ev <= POLICY['evalue']):
                    continue
                eligible += 1
                hit = {'nid': f[2], 'bucket': bucket, 'bitscore': score, 'evalue': ev,
                       'identity': ident / 100, 'query_coverage': length / qlen, 'subject_coverage': length / slen}
                if best_score is None or score > best_score:
                    best_score, best = score, [hit]
                elif score == best_score:
                    best.append(hit)
        for hit in best:
            hit['family'] = self.catalog.lookup(hit['nid'], hit['bucket'])
        families = sorted({h['family'] for h in best})
        status = ('assigned' if len(families) == 1 else 'ambiguous') if best else ('below_threshold' if count else 'verified_no_hit')
        return {'gid': gid, 'representative': rep['rep'], 'sequence_sha256': rep['sequence_sha256'],
                'status': status, 'families': families, 'best_hits': best, 'hit_count': count,
                'eligible_hit_count': eligible, 'best_bitscore': best_score, 'buckets': receipts}



class Round1Evidence:
    """Read original per-member EX batch transactions without relabeling them Step2.

    These are full EX bucket searches preceding pool selection, not the restricted
    round2 pool. Original receipt fingerprints and bucket checksums stay intact.
    """
    def __init__(self, workdir, catalog):
        self.w = Path(workdir).resolve()
        self.catalog = catalog
        self.qid_bytes, self.rows = qid_rows(self.w)
        self.route, self.scopes, self.readers = {}, {}, {}
        self.lock = threading.Lock()
        sources = []
        r1_root = self.w / '.round1_ex_batches'
        receipt_paths = sorted(set(r1_root.glob('case*/.step2_inputs.json')) |
                               set(r1_root.glob('case*/all-hits/.step2_inputs.json')))
        for receipt in receipt_paths:
            raw = receipt.read_bytes()
            value = json.loads(raw)
            namespace = str(receipt.parent.relative_to(r1_root))
            if not re.fullmatch(r'case[0-9]+(/all-hits)?', namespace):
                raise ValueError('Invalid Round1 case namespace')
            self.scopes[namespace] = (receipt.parent, sha(raw))
            sources.append({'namespace': namespace, 'receipt_sha256': sha(raw),
                            'original_fingerprint': value['fingerprint']})
            for rep in value['representatives']:
                q = rep['rep']
                if rep['members'] != [q] or q not in self.rows or q in self.route:
                    raise ValueError('Missing or ambiguous Round1 member evidence')
                self.route[q] = (namespace, ('unbatched_flank', q)
                                 if (value.get('database', {}).get('engine') == 'mmseqs'
                                     and not (receipt.parent / '.exdb_step2' / value['fingerprint'] / 'plan.json').is_file())
                                 else rep['gid'])
        if not sources:
            raise ValueError('No original Round1 EX receipts')
        gtsv = self.w / 'groups/groups.tsv'
        if gtsv.is_file():
            for line in gtsv.read_text().splitlines():
                cols = line.split('\t')
                if len(cols) >= 3 and cols[1] in self.route:
                    for m in cols[2].split(','):
                        if m in self.rows:
                            self.route.setdefault(m, self.route[cols[1]])
        for q, r in self.rows.items():
            if q not in self.route and len(r) > 9 and r[9] == 'FLANKING':
                self.route[q] = (sources[0]['namespace'], ('unbatched_flank', q))
        self.fingerprint = sha(canonical({'evidence_mode': 'round1_member_ex',
            'query_annotations_sha256': sha(self.qid_bytes), 'sources': sources}))

    def search(self, key):
        namespace, gid = key
        with self.lock:
            if namespace not in self.readers:
                scope, expected = self.scopes[namespace]
                if sha((scope / '.step2_inputs.json').read_bytes()) != expected:
                    raise ValueError('Round1 receipt changed while reading')
                self.readers[namespace] = Evidence(self.w, self.catalog, round1_scope=scope)
            reader = self.readers[namespace]
        result = reader.search(gid)
        result['evidence_mode'] = 'round1_member_ex'
        result['original_source_fingerprint'] = reader.fingerprint
        result['source_namespace'] = namespace
        return result


def _read_family_scope_entry(index_and_name):
    index, name = index_and_name
    scope = Path(name)
    local_bytes, local = qid_rows(scope)
    pointer_file = scope / '.ex_case_batch.json'
    pointer = None
    receipt = scope / '.step2_inputs.json'
    if pointer_file.is_file():
        pointer = json.loads(pointer_file.read_text())
        receipt = (scope / pointer['namespace']).resolve() / '.step2_inputs.json'
    elif not receipt.exists():
        for cand in (scope / '.round1_ex_batches/case0/all-hits/.step2_inputs.json',
                     scope / '.round1_ex_batches/case0/.step2_inputs.json'):
            if cand.is_file():
                receipt = cand
                break
    if not receipt.is_file():
        if all(len(r) > 9 and r[9] == 'FLANKING' for r in local.values()):
            local_route = {q: '%d/%s' % (index, q) for q in local}
            return (index, name, scope, local, sha(local_bytes), None, 'unbatched_flank', local_route)
        raise FileNotFoundError(receipt)
    receipt_raw = receipt.read_bytes()
    receipt_sha = sha(receipt_raw)
    rec_data = json.loads(receipt_raw)
    allowed_reps = set(pointer['queries']) if pointer is not None else None
    local_route = {}
    covered = set()
    for rep in rec_data['representatives']:
        if allowed_reps is not None and rep['rep'] not in allowed_reps:
            continue
        for query in rep['members']:
            if query not in local or query in covered:
                raise ValueError('Invalid family evidence routing: ' + name)
            local_route[query] = '%d/%s' % (index, rep['rep'])
            covered.add(query)
    gtsv = scope / 'groups/groups.tsv'
    if covered != set(local) and gtsv.is_file():
        for line in gtsv.read_text().splitlines():
            cols = line.split('\t')
            if len(cols) >= 3 and cols[1] in covered:
                for m in cols[2].split(','):
                    if m in local and m not in covered:
                        local_route[m] = '%d/%s' % (index, cols[1])
                        covered.add(m)
    for q, r in local.items():
        if q not in covered and len(r) > 9 and r[9] == 'FLANKING':
            local_route[q] = '%d/%s' % (index, q)
            covered.add(q)
    if covered != set(local):
        raise ValueError('Incomplete family evidence routing: ' + name)
    return (index, name, scope, local, sha(local_bytes), receipt, receipt_sha, local_route)


def _bulk_fasta_sequences(path, wanted):
    """Stream a combined FASTA once to avoid O(N_flanks) Lustre small-file opens on large runs."""
    found = {}
    cur = None
    parts = []
    with Path(path).open() as src:
        for raw in src:
            if raw.startswith('>'):
                if cur is not None:
                    found[cur] = ''.join(parts)
                hdr = raw[1:].split()
                key = hdr[0] if hdr else ''
                if key in wanted:
                    if key in found:
                        raise ValueError('Duplicate query FASTA header in ' + str(path) + ': ' + key)
                    cur = key
                    parts = []
                else:
                    cur = None
                    parts = []
            elif cur is not None:
                parts.append(''.join(raw.split()))
        if cur is not None:
            found[cur] = ''.join(parts)
    return found


def _screened_global_flanks(workdir, global_rows, routed):
    """Verify Step 0 explicitly planned these flanks without a family EX search."""
    missing = global_rows.keys() - routed.keys()
    if not missing:
        return {}, None
    state = workdir.parent
    plan_path = state.parent / 'case_commands' / 'manifest.json'
    if not plan_path.is_file():
        raise ValueError('Family evidence coverage differs from the global query set')
    plan_bytes = plan_path.read_bytes()
    plan = json.loads(plan_bytes)
    planned = {q for _, members in plan['families'] for q in members}
    if plan['config']['mode'] not in ('singleseq', 'multiseqs') or planned != routed.keys():
        raise ValueError('Global EX routes differ from Step 0 planned family members')
    try:
        from .flank_swissprot import POLICY as screen_policy, SCREEN
    except ImportError:
        from flank_swissprot import POLICY as screen_policy, SCREEN
    prepared = state / 'prepared'
    screen_bytes = (prepared / SCREEN).read_bytes()
    screen_hash = sha(screen_bytes)
    screen = json.loads(screen_bytes)
    if screen_hash != plan.get('flank_screen_sha256') or screen['policy'] != screen_policy:
        raise ValueError('Step 0 flank screen identity mismatch')
    query_bytes, original = qid_rows(prepared)
    if original.keys() != global_rows.keys():
        raise ValueError('Prepared and global query sets differ')
    parameters = plan['config']['parameters']
    deferred = False
    if parameters.get('prefilter_only') or str(parameters.get('prefilter')).lower() in ('on', '1', 'true', 'yes'):
        try:
            from .deferred_flanks import existing_index
        except ImportError:
            from deferred_flanks import existing_index
        deferred = existing_index(state) is not None
    bulk_seqs = None
    if len(missing) >= 128:
        for cand_faa in (workdir / 'filesdir' / 'all.faa', prepared / 'filesdir' / 'all.faa'):
            if cand_faa.is_file():
                bulk_seqs = _bulk_fasta_sequences(cand_faa, missing)
                if bulk_seqs.keys() != missing:
                    bulk_seqs = None
                break
    screened = {}
    for q in sorted(missing):
        row = global_rows[q]
        call = screen['calls'].get(q, {})
        if (len(row) <= 9 or row[9] != 'FLANKING' or row != original[q] or
                call.get('protein') != row[2] or call.get('host') != q.rsplit('@@', 1)[-1] or
                not (call.get('reason') == 'same' or 'thin' in call or deferred)):
            raise ValueError('No verified Step 0 flank exclusion: ' + q)
        if bulk_seqs is not None:
            seq = bulk_seqs[q]
            identifier = q
        else:
            seq_path = workdir / 'filesdir' / q
            if not seq_path.is_file() and not (workdir / '_run' / q).is_file() and (prepared / 'filesdir' / q).is_file():
                seq_path = prepared / 'filesdir' / q
            identifier, seq = sequence(seq_path)
        if identifier != q or not seq:
            raise ValueError('Screened flank sequence identity mismatch: ' + q)
        screened[q] = sha(seq.encode())
    return screened, ('step0_screened_flanks', sha(plan_bytes), screen_hash, sha(query_bytes),
                      sha(canonical(screened)))


class FamilyEvidence:
    """Route global query IDs to the original, independently verified family receipt."""
    def __init__(self, workdir, catalog, threads=1):
        self.qid_bytes, self.rows = qid_rows(workdir)
        self.catalog = catalog
        self.route = {}
        self.scopes = []
        self.readers = {}
        self.lock = threading.Lock()
        fingerprints = []
        scope_names = json.loads((workdir / '.family_scopes.json').read_text())
        workers = min(max(1, int(threads or 1)), 16)

        def _consume_entry(entry):
            index, name, scope, local, local_sha, receipt, receipt_sha, local_route = entry
            if any(q in self.route or self.rows.get(q) != row for q, row in local.items()):
                raise ValueError('Inconsistent family query identity: ' + name)
            fingerprints.append((index, local_sha, receipt_sha))
            self.scopes.append((scope, receipt, receipt_sha))
            self.route.update(local_route)

        if len(scope_names) >= 64 and workers > 1:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for start in range(0, len(scope_names), 512):
                    batch = [(i, scope_names[i]) for i in range(start, min(start + 512, len(scope_names)))]
                    for entry in pool.map(_read_family_scope_entry, batch):
                        _consume_entry(entry)
        else:
            for index, name in enumerate(scope_names):
                _consume_entry(_read_family_scope_entry((index, name)))
        self.screened, source = _screened_global_flanks(workdir, self.rows, self.route)
        if source is not None:
            fingerprints.append(source)
            self.route.update({q: 'screened/' + q for q in self.screened})
        if self.route.keys() != self.rows.keys():
            raise ValueError('Family evidence coverage differs from the global query set')
        self.fingerprint = sha(canonical(fingerprints))

    def search(self, key):
        index, query = key.split('/', 1)
        if index == 'screened':
            return {'gid': -1, 'representative': query, 'sequence_sha256': self.screened[query],
                    'status': 'not_available', 'families': [], 'best_hits': [],
                    'hit_count': 0, 'eligible_hit_count': 0, 'best_bitscore': None,
                    'buckets': [], 'source': 'step0_screened_flank'}
        index = int(index)
        scope, receipt, expected = self.scopes[index]
        if receipt is None:
            _, seq = sequence(scope / 'filesdir' / query)
            return {'gid': -1, 'representative': query, 'sequence_sha256': sha(seq.encode()),
                    'status': 'not_available', 'families': [], 'best_hits': [],
                    'hit_count': 0, 'eligible_hit_count': 0, 'best_bitscore': None,
                    'buckets': [], 'source_family': index}
        with self.lock:
            if index not in self.readers:
                if sha(receipt.read_bytes()) != expected:
                    raise ValueError('Family receipt changed during inference')
                self.readers[index] = load_evidence(scope, self.catalog)
            reader = self.readers[index]
        result = reader.search(reader.route[query])
        result['source_family'] = index
        return result


def load_evidence(workdir, catalog, threads=1):
    w = Path(workdir)
    if (w / '.family_scopes.json').is_file():
        return FamilyEvidence(w, catalog, threads=threads)
    if (w / '.ex_case_batch.json').is_file():
        pointer = json.loads((w / '.ex_case_batch.json').read_text())
        return Evidence(workdir, catalog, case_batch_scope=(w / pointer['namespace']).resolve())
    if (w / '.step2_inputs.json').exists():
        return Evidence(workdir, catalog)
    if (w / '.round1_ex_batches').is_dir():
        return Round1Evidence(workdir, catalog)
    raise ValueError('Neither Step2 nor original Round1 EX evidence is available')


def annotate(db, workdir, queries=None, threads=1):
    catalog = Catalog(db)
    evidence = load_evidence(workdir, catalog, threads=threads)
    selected = sorted(evidence.route if queries is None else set(queries))
    if any(q not in evidence.route for q in selected):
        raise ValueError('Requested query missing Step2 subgroup route')
    gids = sorted({evidence.route[q] for q in selected})
    with ThreadPoolExecutor(max_workers=max(1, int(threads))) as pool:
        results = dict(zip(gids, pool.map(evidence.search, gids)))
    identity = {'schema': 1, 'policy': POLICY, 'source_fingerprint': evidence.fingerprint,
                'family_report_sha256': catalog.registry['report']['sha256'], 'queries': selected}
    # Evidence hashes are included so stale output cannot be silently accepted.
    serialized_results = (results if not isinstance(evidence, Round1Evidence) else
                          {('%s/%s' % (k[0], k[1] if isinstance(k[1], int) else k[1][1])): v
                           for k, v in results.items()})
    key = sha(canonical({'identity': identity, 'evidence': serialized_results}))
    parent = Path(workdir) / 'ex_families'
    parent.mkdir(exist_ok=True)
    dest = parent / key
    rows = []
    for q in selected:
        r = evidence.rows[q]
        d = results[evidence.route[q]]
        hog = r[6] if r[6] not in NA else 'NA'
        family = d['families'][0] if d['status'] == 'assigned' else 'NA'
        rows.append(dict(zip(COLUMNS, [q, r[1], r[2], hog, family,
                    hog if hog != 'NA' else family, 'HOG' if hog != 'NA' else ('EXF' if family != 'NA' else 'NA'),
                    d['status'], 'direct_query' if q == d['representative'] else 'representative_inherited',
                    d['representative'], ';'.join(d['families']) or 'NA',
                    ';'.join(sorted({h['nid'] for h in d['best_hits']})) or 'NA',
                    str(d['best_bitscore']) if d['best_bitscore'] is not None else 'NA',
                    str(Path('ex_families') / key / 'evidence.json') ])))
    text = io.StringIO()
    writer = csv.DictWriter(text, fieldnames=COLUMNS, delimiter='\t', lineterminator='\n')
    writer.writeheader(); writer.writerows(rows)
    payload = {'EX_family_annotations.tsv': text.getvalue().encode(),
               'evidence.json': json.dumps({'identity': identity, 'groups': serialized_results}, sort_keys=True, indent=2).encode() + b'\n'}
    done = {'identity': identity, 'queries': len(rows), 'groups': len(gids),
            'files': {n: {'bytes': len(b), 'sha256': sha(b)} for n, b in payload.items()},
            'scope': 'Similarity-family annotation only; no orthology/paralogy, tree or HGT assertion'}
    tmp = Path(tempfile.mkdtemp(prefix='.family.', dir=str(parent)))
    try:
        for n, b in payload.items():
            (tmp / n).write_bytes(b)
        (tmp / 'complete.json').write_text(json.dumps(done, sort_keys=True, indent=2) + '\n')
        try:
            os.rename(tmp, dest)
        except OSError:
            if not dest.is_dir():
                raise
            for n, expected in done['files'].items():
                checked(dest / n, expected)
            if json.loads((dest / 'complete.json').read_text()) != done:
                raise ValueError('Conflicting global EX family annotation receipt')
    finally:
        if tmp.exists():
            shutil.rmtree(tmp)
    return rows, dest


def table_queries(table, workdir):
    _, qid = qid_rows(workdir)
    full = {r[1]: q for q, r in qid.items()}
    result = []
    with Path(table).open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            q = full.get(row.get('#GeneName', row.get('GeneName', '')))
            if q is None:
                raise ValueError('Final result gene lacks an exact query identity')
            result.append(q)
    return result


def og_family(annotation):
    """One display family: native HOG first, otherwise an unambiguous EXF."""
    hog = annotation.get('HOG', 'NA')
    if hog not in NA and hog is not None:
        return hog, 'HOG'
    family = annotation.get('EXFamilyID', 'NA')
    if annotation.get('EXFamilyStatus') == 'assigned' and family not in NA and family is not None:
        return family, 'EXF'
    return 'NA', 'NA'


def augment_table(table, rows, destination=None, evidence_destination=None):
    """Automatic inference appends columns to its newly generated table;
    the explicit backfill CLI always writes a separate derived copy.
    """
    table = Path(table); destination = Path(destination or table)
    byname = {r['GeneName']: r for r in rows}
    if len(byname) != len(rows):
        raise ValueError('Duplicate family annotation gene identity')
    columns = ['OGFamily', 'FamilySource', 'EXFamilyStatus', 'EXEvidence']
    replaced = {'HOG', 'HOGTerm', 'OG1157Term', 'EXFamilyID', 'FamilyID', 'OGFamily'}
    with table.open() as f:
        reader = csv.DictReader(f, delimiter='\t'); header = reader.fieldnames
        if not header or not any(k in header for k in ('#GeneName', 'GeneName')):
            raise ValueError('Unsupported final table header')
        contents = list(reader)
    output_header = []
    for name in header:
        if name in replaced:
            if 'OGFamily' not in output_header:
                output_header.append('OGFamily')
        else:
            output_header.append(name)
    output_header += [k for k in columns if k not in output_header]
    provenance = []
    for row in contents:
        annotation = byname[row.get('#GeneName', row.get('GeneName'))]
        old_hog = row.get('HOG', row.get('HOGTerm', 'NA'))
        if old_hog in NA and row.get('FamilySource') == 'HOG':
            old_hog = row.get('OGFamily', 'NA')
        if old_hog not in NA and old_hog != annotation['HOG']:
            raise ValueError('Existing native HOG differs from query provenance')
        family, source = og_family(annotation)
        provenance.append({'GeneName': annotation['GeneName'], 'Shortname': row.get('Shortname', annotation.get('Shortname', 'NA')),
                           'HOG': annotation['HOG'], 'EXFamilyID': annotation.get('EXFamilyID', 'NA'),
                           'OGFamily': family, 'FamilySource': source,
                           'EXFamilyStatus': annotation.get('EXFamilyStatus', 'not_available'),
                           'EXEvidence': annotation.get('EXEvidence', 'NA')})
        for key in replaced: row.pop(key, None)
        row.update(OGFamily=family, FamilySource=source,
                   EXFamilyStatus=annotation.get('EXFamilyStatus', 'not_available'),
                   EXEvidence=annotation.get('EXEvidence', 'NA'))
    out = io.StringIO(); writer = csv.DictWriter(out, fieldnames=output_header, delimiter='\t', lineterminator='\n')
    writer.writeheader(); writer.writerows(contents)
    data = out.getvalue().encode()
    if destination != table and destination.exists():
        if destination.read_bytes() != data:
            raise ValueError('Refusing to overwrite a different backfilled table')
    evidence_destination = Path(evidence_destination or destination.parent / 'family_evidence' / 'OGFamily_sources.tsv')
    evidence_destination.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix='.family-evidence.', dir=str(evidence_destination.parent))
    try:
        with os.fdopen(fd, 'w') as stream:
            w = csv.DictWriter(stream, fieldnames=['GeneName','Shortname','HOG','EXFamilyID','OGFamily','FamilySource','EXFamilyStatus','EXEvidence'], delimiter='\t', lineterminator='\n')
            w.writeheader(); w.writerows(provenance)
        os.replace(name, evidence_destination)
    finally:
        if os.path.exists(name): os.unlink(name)
    fd, name = tempfile.mkstemp(prefix='.family-table.', dir=str(destination.parent))
    try:
        with os.fdopen(fd, 'wb') as f:
            f.write(data)
        os.replace(name, destination)
    finally:
        if os.path.exists(name): os.unlink(name)
    return destination


def merge_cases(db, workdir, folders, table=None):
    """Merge explicit checked case receipts. Never search or change old results."""
    catalog = Catalog(db); evidence = load_evidence(workdir, catalog)
    rows, seen, sources = [], set(), []
    for name in folders:
        folder = Path(name).resolve()
        done_bytes = (folder / 'complete.json').read_bytes()
        done = json.loads(done_bytes); ident = done['identity']
        if (ident['source_fingerprint'] != evidence.fingerprint or
                ident['family_report_sha256'] != catalog.registry['report']['sha256'] or
                ident['policy'] != POLICY):
            raise ValueError('Family case identity mismatch')
        for filename, info in done['files'].items():
            checked(folder / filename, info)
        data = checked(folder / 'EX_family_annotations.tsv', done['files']['EX_family_annotations.tsv'])
        part = list(csv.DictReader(io.StringIO(data.decode()), delimiter='\t'))
        ids = [r['QueryID'] for r in part]
        if len(ids) != len(set(ids)) or set(ids) != set(ident['queries']) or seen.intersection(ids):
            raise ValueError('Overlapping or incorrect family case coverage')
        for r in part:
            q = evidence.rows[r['QueryID']]
            if r['GeneName'] != q[1] or r['Shortname'] != q[2]:
                raise ValueError('Family case query identity mismatch')
        rows.extend(part); seen.update(ids)
        sources.append({'path': str(folder), 'complete_sha256': sha(done_bytes)})
    if seen != set(evidence.route):
        raise ValueError('Family case coverage is incomplete')
    rows.sort(key=lambda r: r['QueryID'])
    identity = {'schema': 1, 'source_fingerprint': evidence.fingerprint,
                'family_report_sha256': catalog.registry['report']['sha256'], 'policy': POLICY,
                'queries': sorted(seen), 'case_sources': sources}
    key = 'merged_' + sha(canonical(identity))
    parent = Path(workdir) / 'ex_families'; dest = parent / key
    tmp = Path(tempfile.mkdtemp(prefix='.merge.', dir=str(parent)))
    try:
        with (tmp / 'EX_family_annotations.tsv').open('w') as f:
            w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter='\t', lineterminator='\n')
            w.writeheader(); w.writerows(rows)
        if table:
            augment_table(table, rows, tmp / 'HGT_final_info.with_EX_families.txt')
        files = {p.name: {'bytes': p.stat().st_size, 'sha256': sha(p.read_bytes())} for p in tmp.iterdir()}
        done = {'identity': identity, 'queries': len(rows), 'files': files,
                'status_counts': {s: sum(r['EXFamilyStatus'] == s for r in rows) for s in sorted({r['EXFamilyStatus'] for r in rows})}}
        (tmp / 'complete.json').write_text(json.dumps(done, sort_keys=True, indent=2) + '\n')
        try:
            os.rename(tmp, dest)
        except OSError:
            if not dest.is_dir(): raise
            if json.loads((dest / 'complete.json').read_text()) != done:
                raise ValueError('Conflicting family merge receipt')
            for n, info in files.items(): checked(dest / n, info)
    finally:
        if tmp.exists(): shutil.rmtree(tmp)
    return dest


def inference_hook(db, workdir, directory=None, table=None, threads=1):
    def _fallback_native_augment(status_val='NA'):
        if table:
            _, qid = qid_rows(workdir)
            native = [{'GeneName': r[1], 'Shortname': r[2], 'HOG': r[6],
                       'EXFamilyID': 'NA', 'EXFamilyStatus': status_val, 'EXEvidence': 'NA'}
                      for r in qid.values()]
            augment_table(table, native)
            from lib.functional_metadata import enrich_table
            enrich_table(db, workdir, table, threads=threads)

    if not configured(db):
        _fallback_native_augment('not_configured')
        return None
    if table:
        queries = table_queries(table, workdir)
    else:
        _, qid = qid_rows(workdir)
        names = {p.name[:-9] for p in Path(directory).glob('*.treefile')}
        queries = [q for q, r in qid.items() if r[1] in names]
    try:
        rows, folder = annotate(db, workdir, queries, threads)
    except (UnsupportedExEngineError, ExCacheCleanedError) as exc:
        print(f'[EX families] WARN: {exc}; degrading gracefully to EXFamilyStatus=NA.')
        _fallback_native_augment('NA')
        return None
    if table:
        augment_table(table, rows)
        from lib.functional_metadata import enrich_table
        enrich_table(db, workdir, table, threads=threads)
    print('[EX families] %d queries; audited side table: %s' % (len(rows), folder / 'EX_family_annotations.tsv'))
    return folder


def cli(argv):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('--ex-family-annotate-only', action='store_true')
    parser.add_argument('--ex-family-lookup', nargs='+')
    parser.add_argument('-db', '--db', required=True)
    parser.add_argument('-workdir', '--workdir')
    parser.add_argument('-th', '--th', type=int, default=1)
    parser.add_argument('-pj', '--pj', type=int, default=1)
    parser.add_argument('-case', '--case', type=int, default=0)
    parser.add_argument('-case-id', '--case-id', type=int, default=0)
    parser.add_argument('--table', help='Existing final table; write a derived copy, never overwrite it')
    parser.add_argument('--merge-cases', nargs='+', help='Explicit completed case folders; verify full coverage and merge')
    args = parser.parse_args(argv)
    if args.ex_family_lookup:
        c = Catalog(args.db)
        print('EXSequenceID\tEXFamilyID')
        for nid in args.ex_family_lookup: print(nid + '\t' + c.lookup(nid))
        return 0
    if not args.workdir or min(args.th, args.pj) < 1 or args.case < 0 or args.case_id < 0 or args.case_id > args.case:
        parser.error('Require workdir, positive threads and a valid case/case-id')
    if args.merge_cases:
        if args.case: parser.error('Merge is not a shard')
        print(merge_cases(args.db, args.workdir, args.merge_cases, args.table) / 'EX_family_annotations.tsv')
        return 0
    if args.table and args.case:
        parser.error('Table augmentation is one merge operation; finish case side tables first')
    if args.case and not args.case_id:
        base = [sys.executable, str(Path(__file__).resolve().parents[1] / 'hgtstart'),
                '--ex-family-annotate-only', '-db', args.db, '-workdir', args.workdir,
                '-th', str(args.th), '-pj', str(args.pj), '-case', str(args.case)]
        for i in range(1, args.case + 1):
            print(' '.join(shlex.quote(x) for x in base + ['-case-id', str(i)]))
        return 0
    if args.table and args.case:
        parser.error('Table augmentation is one merge operation; finish case side tables first')
    queries = table_queries(args.table, args.workdir) if args.table else None
    if args.case_id:
        evidence = load_evidence(args.workdir, Catalog(args.db))
        keys = set(sorted(set(evidence.route.values()))[args.case_id-1::args.case])
        queries = [q for q, key in evidence.route.items() if key in keys]
    rows, folder = annotate(args.db, args.workdir, queries, args.th * args.pj)
    if args.table:
        augment_table(args.table, rows, folder / 'HGT_final_info.with_EX_families.txt')
    print(folder / 'EX_family_annotations.tsv')
    return 0
