"""Positive-only Swiss-Prot shortcut for sequence-mode flank evidence."""
from concurrent.futures import ThreadPoolExecutor
import json
import math
import hashlib
import fcntl
import os
from pathlib import Path
import re
import subprocess
import tempfile

if __package__:
    from .vendor_tools import find_tool
else:
    from vendor_tools import find_tool

SCREEN = 'flank_swissprot_screen.json'
LEGACY_SCREEN_BACKUP = 'flank_swissprot_screen.legacy_step0.json'
if __package__:
    from .flank_votes import POLICY, vote
else:
    from flank_votes import POLICY, vote
LIMIT = 100
OX = re.compile(r'\bOX=(\d+)\b')


def classify(lines, hosts, rank_of, raw=False):
    groups = {q: [] for q in hosts}
    for line in lines:
        q, raw_, title = line.rstrip('\n').split('\t', 2)
        score = float(raw_)
        if not math.isfinite(score) or score <= 0:
            raise ValueError('Invalid Swiss-Prot bit score for ' + q)
        match = OX.search(title)
        groups[q].append((title.split()[0], match.group(1) if match else '', score))
    votes = {}
    raws = {}
    for q, hits in groups.items():
        raws[q] = hits
        votes[q] = vote(hits, hosts[q], rank_of,
                        min(h[2] for h in hits) if len(hits) >= LIMIT else None)
    return (votes, raws) if raw else votes


def sequences(path, wanted):
    """Read exact FASTA identifiers, never using a shorter accession as a match."""
    found = {}
    key = None
    with open(path) as src:
        for line in src:
            if line.startswith('>'):
                key = line[1:].split()[0]
                if key not in wanted:
                    key = None
                elif key in found:
                    raise ValueError('Duplicate flank protein ID in ' + str(path) + ': ' + key)
                else:
                    found[key] = []
            elif key:
                found[key].append(line.strip())
    return {key: ''.join(parts) for key, parts in found.items()}


def swiss_mmseqs_index(source, threads):
    """Cache the Swiss-Prot database once per reference and MMseqs executable."""
    exe = Path(find_tool('mmseqs')).resolve()
    source = source.resolve()
    signature = [(str(p), p.stat().st_size, p.stat().st_mtime_ns) for p in (source, exe)]
    key = hashlib.sha256(json.dumps(signature).encode()).hexdigest()
    cache = Path(os.environ.get('XDG_CACHE_HOME') or Path.home()/'.cache')/'hgtstart/swissprot'
    cache.mkdir(parents=True, exist_ok=True)
    dest = cache/key
    if (dest/'ready').is_file():
        return dest/'swiss'
    with (cache/(key+'.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not (dest/'ready').is_file():
            with tempfile.TemporaryDirectory(dir=cache) as staging:
                tmp = Path(staging)
                target = tmp/'database'
                target.mkdir()
                fasta = tmp/'swiss.fa'
                subprocess.run([find_tool('diamond'),'getseq','-d',source,'-o',fasta],check=True)
                subprocess.run([exe,'createdb',fasta,target/'swiss'], check=True,stdout=subprocess.DEVNULL)
                subprocess.run([exe,'createindex',target/'swiss',tmp/'index-work','-s','5.7',
                                '--search-type','1','--threads',str(threads)],check=True,stdout=subprocess.DEVNULL)
                (target/'ready').write_text(json.dumps(signature))
                target.rename(dest)
    return dest/'swiss'


def search(queries, db, threads, work, rank_of, jobs=1, with_raw=False):
    """Queries map unique tokens to (host taxid, protein). No index means use thin.

    with_raw=True additionally attaches the host-independent raw hit list
    (subject, taxid, score), the originating host and the truncated-at score,
    so a project-global cache can recompute the host-relative vote per assembly.
    """
    if not queries:
        return {}
    root = Path(db)
    if (root/'routinedatabase').is_dir():
        root = root/'routinedatabase'
    index = root/'uniprot/uniprot_sprot.dmnd'
    if not index.is_file():
        return {q: dict(reason='no_swiss_database', bits=0, taxids=[]) for q in queries}
    index = swiss_mmseqs_index(index, threads)
    count = min(jobs, len(queries))
    chunks = [{} for _ in range(count)]
    for i, (token, entry) in enumerate(queries.items()):
        chunks[i % count][token] = entry
    with tempfile.TemporaryDirectory(dir=work, prefix='flank-sp-') as tmp:
        def run_batch(item):
            i, chunk = item
            folder = Path(tmp)/str(i)
            folder.mkdir()
            fasta, hits = folder/'q.faa', folder/'hits.tsv'
            with fasta.open('w') as out:
                for token, (_, seq) in chunk.items():
                    if not seq:
                        raise ValueError('Empty flank sequence: ' + token)
                    out.write('>' + token + '\n' + seq + '\n')
            subprocess.run([find_tool('mmseqs'), 'easy-search', fasta, index, hits, folder/'tmp',
                            '--threads',str(threads),'-s','5.7','-e','1e-5','--max-seqs',str(LIMIT),
                            '--format-output','query,bits,theader'],check=True,stdout=subprocess.DEVNULL)
            return hits
        result = {}
        with ThreadPoolExecutor(max_workers=count) as workers:
            for chunk, hits in zip(chunks, workers.map(run_batch, enumerate(chunks))):
                with hits.open() as stream:
                    votes, raws = classify(stream, {q: v[0] for q, v in chunk.items()}, rank_of, raw=True)
                    if with_raw:
                        for q, v in votes.items():
                            v['raw_hits'] = raws[q]
                            v['host'] = str(chunk[q][0])
                            v['truncated_at'] = (min(h[2] for h in raws[q])
                                                 if len(raws[q]) >= LIMIT else None)
                    result.update(votes)
        return result


def prepare(args, rows, groups, rank_of):
    directory = Path(args.workdir)
    flank_rows = {r[0]:r for r in rows if len(r)>9 and r[9]=='FLANKING'}
    proteins = sequences(directory/'filesdir/all.faa', flank_rows) if flank_rows else {}
    queries = {n:(n.rsplit('@@',1)[1], proteins[n]) for n in flank_rows}
    from contig_flanks import prior_calls
    cached = prior_calls(args)
    calls = {}
    for n,r in flank_rows.items():
        entry=cached.get((os.path.realpath(r[3]),queries[n][0],r[2]))
        if entry and 'swiss' in entry:
            calls[n]=dict(entry['swiss'])
            if 'thin' in entry:calls[n]['thin']=entry['thin']
    calls.update(search({n:v for n,v in queries.items() if n not in calls},args.db,args.th,directory,rank_of,jobs=args.pj))
    for n, call in calls.items():
        r = flank_rows[n]
        call.update(protein=r[2], proteome=os.path.realpath(r[3]), host=queries[n][0])
    record = dict(policy=POLICY, level=args.taxonresolution, calls=calls)
    (directory/SCREEN).write_text(json.dumps(record, sort_keys=True)+'\n')
    passed = {n for n,c in calls.items() if c['reason']=='same' or 'thin' in c}
    if (getattr(args,'prefilter','off') in ('on','1',True) or getattr(args,'prefilter_only',False)) and calls:
        import deferred_flanks
        if deferred_flanks.prepare(args, rows, calls):
            passed = set(calls)
    kept = []
    for family, members in groups:
        rest = [n for n in members if n not in passed]
        if rest:
            if family.startswith('__nohog__:') and family.split(':',1)[1] in passed:
                family = '__nohog__:' + rest[0]
            kept.append((family, rest))
    return kept


def rank_reader(database, level):
    """Load exactly the same lineage reader and ranks used by inferHGT."""
    from functools import lru_cache
    import runpy
    functions = runpy.run_path(str(Path(__file__).resolve().parents[1]/'blocks/inferHGT'))
    taxonomy = functions['TaxonomyDB']()
    taxdir = Path(functions['_rdbase'](database))/'taxdump'
    for filename, loader in [('nodes.dmp',taxonomy.load_nodes),('names.dmp',taxonomy.load_names),
                             ('merged.dmp',taxonomy.load_merged)]:
        if (taxdir/filename).is_file():
            loader(str(taxdir/filename))
    header = functions['get_taxonomy_header']
    index = {1: 0, 2: 1, 3: 2}.get(level, 2)
    return lru_cache(maxsize=32768)(lambda t: header(t, taxonomy)[index])


def ensure_compatible_screen_file(screen_path, default_level=None):
    """Upgrade a cross-version Step 0 flank screen working copy to current POLICY in place.

    Never mutates `prepared/`; writes `flank_swissprot_screen.legacy_step0.json` next to
    `screen_path` for audit provenance and resets `calls` to `{}` so legacy policy calls
    (e.g. `swiss-same-else-thin-v1`) never mix into `flank-mmseqs-s5.7-top5-majority-v1`,
    while keeping `Frontier.enabled = True` for dynamic batched MMseqs2 evaluation.
    """
    p = Path(screen_path)
    if not p.is_file():
        return False, None, default_level
    saved = json.loads(p.read_text())
    saved_policy = saved.get('policy')
    saved_level = saved.get('level')
    if saved_policy == POLICY:
        eff_lv = saved_level if saved_level is not None else (3 if default_level is None else default_level)
        if saved_level is None:
            upgraded = dict(saved, level=eff_lv)
            tmp = p.with_suffix('.json.tmp')
            tmp.write_text(json.dumps(upgraded, sort_keys=True) + '\n')
            tmp.replace(p)
        return False, POLICY, eff_lv

    eff_level = default_level if default_level is not None else (saved_level if saved_level is not None else 3)
    backup = p.with_name(LEGACY_SCREEN_BACKUP)
    try:
        if not backup.exists():
            btmp = backup.with_suffix('.json.tmp')
            btmp.write_text(p.read_text())
            btmp.replace(backup)
        upgraded = {
            'policy': POLICY,
            'level': eff_level,
            'calls': {},
            'upgraded_from_policy': saved_policy,
        }
        tmp = p.with_suffix('.json.tmp')
        tmp.write_text(json.dumps(upgraded, sort_keys=True) + '\n')
        tmp.replace(p)
    except OSError:
        pass
    return True, saved_policy, eff_level


def _find_existing_global_swiss_cache(work):
    cur = Path(work).resolve()
    ancestors = [cur, *list(cur.parents)[:6]]
    for cand_dir in ancestors:
        cand = cand_dir / 'swissprot_evidence.sqlite3'
        if cand.is_file():
            return cand
    for cand_dir in ancestors:
        if cand_dir.name == '.hgtstart6' and cand_dir.is_dir():
            return cand_dir / 'swissprot_evidence.sqlite3'
    return None


class Frontier:
    def __init__(self, work, level):
        path = Path(work)/SCREEN
        self.screen_path = path
        self.level = level
        self.enabled = path.is_file()
        self.calls = {}
        self._raw_calls = {}
        self._saved_extra = {}
        self.used = {}
        self.votes = {}
        self.upgraded_from_policy = None
        if self.enabled:
            saved = json.loads(path.read_text())
            saved_policy = saved.get('policy')
            if saved_policy != POLICY:
                ensure_compatible_screen_file(path, default_level=level)
                self.upgraded_from_policy = saved_policy
                self._saved_extra = {'upgraded_from_policy': saved_policy}
                self.calls = {}
                self._raw_calls = {}
            else:
                saved_level = saved.get('level', level)
                if saved_level != level:
                    raise ValueError('Flank screening policy or taxonomic rank differs from Step 0')
                self._saved_extra = {
                    k: v for k, v in saved.items()
                    if k not in ('policy', 'level', 'calls')
                }
                raw_calls = saved.get('calls') or {}
                self._raw_calls = dict(raw_calls)
                self.calls = {
                    (os.path.realpath(v['proteome']), str(v['host']), v['protein']): v
                    for v in raw_calls.values()
                    if isinstance(v, dict) and 'proteome' in v and 'host' in v and 'protein' in v
                }
                for call in self.calls.values():
                    if call.get('quality_policy') != 'protein-min40-homopolymer-v1':
                        call.pop('thin', None)
                        call.pop('thin_vote', None)

    def _persist_screen(self, new_entries):
        if not self.enabled or not new_entries:
            return
        for (path, host, gene), hit in new_entries.items():
            clean_hit = {k: v for k, v in hit.items() if k != 'raw_hits'}
            clean_hit.update(proteome=path, host=str(host), protein=gene)
            p_hash = hashlib.sha1(path.encode()).hexdigest()[:10]
            self._raw_calls[f'step2:{host}:{gene}@{p_hash}'] = clean_hit
        payload = dict(self._saved_extra, policy=POLICY, level=self.level, calls=self._raw_calls)
        try:
            tmp = self.screen_path.with_name(f'.{self.screen_path.name}.tmp.{os.getpid()}')
            tmp.write_text(json.dumps(payload, sort_keys=True) + '\n')
            tmp.replace(self.screen_path)
        except OSError:
            pass

    def add(self, requests, database, threads, work, rank_of):
        """Combine newly requested loci across input proteomes in one MMseqs2 batch (plus global SHA256 cache)."""
        if not self.enabled:
            return
        keys = []
        queries = {}
        for (fasta, host), genes in requests.items():
            path = os.path.realpath(fasta)
            wanted = {g for g in genes if (path,host,g) not in self.calls}
            if not wanted:
                continue
            found = sequences(path, wanted)
            for gene in sorted(wanted):
                key = (path,host,gene)
                if gene not in found:
                    raise ValueError('Missing requested flank protein ' + gene + ' in ' + path)
                keys.append(key)
                queries[str(len(keys)-1)] = (host,found[gene])
        if not queries:
            return

        newly_added = {}
        cache_conn = None
        cache_db_stamp = None
        cache_path = _find_existing_global_swiss_cache(work)
        if cache_path is not None and database:
            try:
                import sqlite3
                if __package__:
                    from . import flanking_cases as _fc
                else:
                    import flanking_cases as _fc
                cache_db_stamp = json.dumps(_fc.database_stamp(database), sort_keys=True)
                cache_conn = sqlite3.connect(str(cache_path), timeout=30)
                cache_conn.execute('PRAGMA journal_mode=WAL')
                cache_conn.execute('PRAGMA busy_timeout=30000')
                cache_conn.execute('CREATE TABLE IF NOT EXISTS hits(source TEXT, sha256 TEXT, protein TEXT, data TEXT, policy TEXT, db_stamp TEXT, host TEXT, PRIMARY KEY(source, sha256))')
                cache_conn.execute('CREATE TABLE IF NOT EXISTS hit_engine(source TEXT, sha256 TEXT, engine TEXT, PRIMARY KEY(source, sha256))')
                cached_by_sha = {}
                for c_sha, c_data, c_pol, c_stamp, c_host in cache_conn.execute(
                        "select sha256,data,policy,db_stamp,host from hits where source='swiss'"):
                    if c_pol == POLICY and c_stamp == cache_db_stamp:
                        cached_by_sha[c_sha] = (json.loads(c_data), str(c_host))
                remaining_queries = {}
                for token, (host, seq) in queries.items():
                    seq_sha = hashlib.sha256(seq.encode()).hexdigest()
                    if seq_sha in cached_by_sha:
                        rec, orig_host = cached_by_sha[seq_sha]
                        k_item = keys[int(token)]
                        if orig_host == str(host):
                            entry = dict(rec, proteome=k_item[0], host=str(k_item[1]), protein=k_item[2])
                            self.calls[k_item] = entry
                            newly_added[k_item] = entry
                            continue
                        if 'raw_hits' in rec:
                            entry = vote(
                                rec['raw_hits'], str(host), rank_of, rec.get('truncated_at')
                            )
                            entry.update(proteome=k_item[0], host=str(k_item[1]), protein=k_item[2])
                            self.calls[k_item] = entry
                            newly_added[k_item] = entry
                            continue
                    remaining_queries[token] = (host, seq)
                queries = remaining_queries
            except Exception:
                if cache_conn is not None:
                    try:
                        cache_conn.close()
                    except Exception:
                        pass
                cache_conn = None
                cache_db_stamp = None

        try:
            if queries:
                use_raw = cache_conn is not None
                searched = search(queries, database, threads, work, rank_of, with_raw=use_raw)
                if cache_conn is not None and cache_db_stamp is not None:
                    try:
                        with cache_conn:
                            for token, hit in searched.items():
                                if 'raw_hits' not in hit:
                                    continue
                                key = keys[int(token)]
                                host, seq = queries[token]
                                seq_sha = hashlib.sha256(seq.encode()).hexdigest()
                                cache_conn.execute(
                                    'insert or replace into hits values(?,?,?,?,?,?,?)',
                                    ('swiss', seq_sha, key[2], json.dumps(hit, sort_keys=True),
                                     POLICY, cache_db_stamp, str(host)),
                                )
                                cache_conn.execute(
                                    'insert or replace into hit_engine values(?,?,?)',
                                    ('swiss', seq_sha, 'mmseqs'),
                                )
                            cache_conn.commit()
                    except Exception:
                        pass
                for token, hit in searched.items():
                    k_item = keys[int(token)]
                    entry = dict(hit, proteome=k_item[0], host=str(k_item[1]), protein=k_item[2])
                    self.calls[k_item] = entry
                    newly_added[k_item] = entry
            self._persist_screen(newly_added)
        finally:
            if cache_conn is not None:
                try:
                    cache_conn.close()
                except Exception:
                    pass

    def passed(self, key):
        return self.calls.get(key, {}).get('reason') == 'same'

    def write(self, path):
        import csv
        with open(path,'w') as out:
            table = csv.writer(out,delimiter='\t',lineterminator='\n')
            table.writerow(['proteome','host_taxid','protein','decision_database','call',
                            'swiss_screen','best_bits','best_taxids','same_votes','other_votes','unclassified','top_subjects'])
            for key,(source,call,score,taxa) in sorted(self.used.items()):
                vote = self.calls.get(key,{}) if source=='Swiss-Prot' else self.votes.get(key,{})
                table.writerow([*key,source,call,self.calls.get(key,{}).get('reason','not_searched'),
                                score,','.join(sorted(taxa)),vote.get('same_votes',''),vote.get('other_votes',''),
                                vote.get('unclassified',''),json.dumps(vote.get('top',[]))])
