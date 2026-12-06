"""Unique tree display names; never merge distinct source sequence identifiers."""
from collections import Counter
import fcntl
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile
try:
    from .member_artifacts import leaf_spans, quote_label
except ImportError:
    from member_artifacts import leaf_spans, quote_label

BARE_NID_RE = re.compile(r'^(n_+\d+)@@(\d+)$')
BARE_BLAST_HDR_BYTES_RE = re.compile(rb'^>(n_+\d+@@\d+)(?:\s|$)')
BARE_BACKFILL_RECEIPT = '.bare_nid_backfill.json'
BARE_BACKFILL_SCHEMA = 2

_CHROMALVEOLATE = {
    '33630': ('Chromalveolate', 'Alveolata'),
    '543769': ('Chromalveolate', 'Rhizaria'),
    '33634': ('Chromalveolate', 'Stramenopiles'),
    '3027': ('Chromalveolate', 'Cryptophyta'),
    '2830': ('Chromalveolate', 'Haptophyta'),
}
_BASAL_EUK_KINGDOM = {
    '38254': ('Glaucophyta', 'Glaucophyta'),       # Glaucocystophyceae (e.g. Cyanophora paradoxa 2762)
    '3027285': ('Glaucophyta', 'Glaucophyta'),     # Glaucophyta phylum/clade
    '554915': ('Amoebozoa', None),                 # Amoebozoa
    '2611352': ('Excavata', None),                 # Discoba
    '2611341': ('Excavata', None),                 # Metamonada
    '172820': ('Apusozoa', None),                  # Apusozoa
}
_MODERN_KINGDOM_TO_DOMAIN = {
    'Methanobacteriati': 'Archaea',
    'Thermoproteati': 'Archaea',
    'Promethearchaeati': 'Archaea',
    'Nanobdellati': 'Archaea',
    'Bacillati': 'Bacteria',
    'Pseudomonadati': 'Bacteria',
    'Thermotogati': 'Bacteria',
    'Fusobacteriati': 'Bacteria',
    'Abadenavirae': 'Viruses',
    'Bamfordvirae': 'Viruses',
    'Helvetiavirae': 'Viruses',
    'Heunggongvirae': 'Viruses',
    'Loebvirae': 'Viruses',
    'Orthornavirae': 'Viruses',
    'Pararnavirae': 'Viruses',
    'Sangervirae': 'Viruses',
    'Shotokuvirae': 'Viruses',
    'Trapavirae': 'Viruses',
    'Zilligvirae': 'Viruses',
    'Monodnaviria': 'Viruses',
    'Riboviria': 'Viruses',
    'Varidnaviria': 'Viruses',
    'Duplodnaviria': 'Viruses',
    'Adnaviria': 'Viruses',
    'Ribozyviria': 'Viruses',
}


def resolve_taxdump_dir(dbpath):
    if not dbpath:
        return None
    base = Path(dbpath)
    for rel in ('routinedatabase/taxdump', 'taxdump', 'routinedatabase/taxonomy', 'taxonomy', '.'):
        cand = base / rel if rel != '.' else base
        if (cand / 'nodes.dmp').is_file() and (cand / 'names.dmp').is_file():
            return cand.resolve()
    return None


@lru_cache(maxsize=4)
def _load_taxdump_cached(taxdir_str, nodes_mtime_ns, names_mtime_ns, merged_mtime_ns):
    taxdir = Path(taxdir_str)
    parent, rank, names = {}, {}, {}
    nodes = taxdir / 'nodes.dmp'
    namesf = taxdir / 'names.dmp'
    merged = taxdir / 'merged.dmp'
    if nodes.is_file():
        with nodes.open() as f:
            for line in f:
                m = re.match(r'(\d+)\s*\|\s*(\d+)\s*\|\s*([^|]+)\s*\|', line)
                if m and m.group(1) != m.group(2):
                    parent[m.group(1)] = m.group(2)
                    rank[m.group(1)] = m.group(3).strip()
    if namesf.is_file():
        with namesf.open() as f:
            for line in f:
                m = re.match(r'(\d+)\s*\|\s*([^|]+)\s*\|\s*[^|]*\s*\|\s*scientific name', line)
                if m:
                    names[m.group(1)] = m.group(2).strip()
    if merged.is_file():
        with merged.open() as f:
            for line in f:
                m = re.match(r'(\d+)\s*\|\s*(\d+)\s*\|', line)
                if m:
                    parent[m.group(1)] = m.group(2)
    return parent, rank, names


def load_taxdump_maps(dbpath):
    taxdir = resolve_taxdump_dir(dbpath)
    if taxdir is None:
        return {}, {}, {}
    nodes_ns = (taxdir / 'nodes.dmp').stat().st_mtime_ns
    names_ns = (taxdir / 'names.dmp').stat().st_mtime_ns
    merged_p = taxdir / 'merged.dmp'
    merged_ns = merged_p.stat().st_mtime_ns if merged_p.is_file() else 0
    return _load_taxdump_cached(str(taxdir), nodes_ns, names_ns, merged_ns)


def lineage_split_3term(taxid, parent, rank, names):
    """Replicate buildtree lineage_split -> (kingdom, phylum, class, species)."""
    species = genus = class_ = phylum = kingdom = superkingdom = 'NA'
    cur = str(taxid)
    loop = 0
    springid = None
    while loop < 100:
        if cur in _CHROMALVEOLATE:
            kingdom, phylum = _CHROMALVEOLATE[cur]
            break
        if cur in _BASAL_EUK_KINGDOM:
            k_override, p_override = _BASAL_EUK_KINGDOM[cur]
            kingdom = k_override
            if p_override and phylum == 'NA':
                phylum = p_override
            break
        name = names.get(cur, '').replace('.', '')
        rankn = rank.get(cur, '')
        if name == 'Opisthokonta':
            kingdom = 'Opisthokonta.' + (names.get(springid, '') if springid else '')
            break
        if rankn == 'species':
            species = name.replace(' ', '_')
        elif rankn == 'genus':
            genus = name
        elif rankn == 'class':
            class_ = name
        elif rankn == 'phylum':
            phylum = name
        elif rankn == 'kingdom':
            kingdom = name
        elif rankn in ('superkingdom', 'domain'):
            superkingdom = name
            break
        springid = cur
        p = parent.get(cur)
        if not p or p == cur:
            break
        cur = p
        loop += 1
    if kingdom in _MODERN_KINGDOM_TO_DOMAIN:
        kingdom = _MODERN_KINGDOM_TO_DOMAIN[kingdom]
    if superkingdom in _MODERN_KINGDOM_TO_DOMAIN:
        superkingdom = _MODERN_KINGDOM_TO_DOMAIN[superkingdom]
    if superkingdom in ('Bacteria', 'Archaea', 'Viruses'):
        kingdom = superkingdom
    if kingdom == 'NA' and superkingdom != 'NA':
        kingdom = superkingdom
    if phylum == 'Rhodophyta':
        kingdom = phylum
    elif phylum in ('Glaucophyta', 'Glaucocystophyceae'):
        kingdom = 'Glaucophyta'
        phylum = 'Glaucophyta'
    if species == 'NA':
        species = genus
    if class_ == 'NA':
        class_ = phylum
    return (kingdom, phylum, class_, species)


def lineage_3term(taxid, parent, rank, names):
    k, p, _c, s = lineage_split_3term(taxid, parent, rank, names)
    return '%s--%s--%s' % (k, p, s)


def format_bare_nid_3term(nid, parent, rank, names):
    m = BARE_NID_RE.fullmatch(nid)
    if not m:
        return nid
    nid_base, tid = m.group(1), m.group(2)
    return '%s.%s@@%s' % (lineage_3term(tid, parent, rank, names), nid_base, tid)


def _atomic_write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix='.' + path.name + '.', dir=str(path.parent))
    try:
        with os.fdopen(fd, 'w') as stream:
            stream.write(text)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def _scan_bare_tree_file(tf, query_nids):
    try:
        text = tf.read_text()
        spans = list(leaf_spans(text))
    except (OSError, ValueError):
        return (tf, False, None)
    bare_in_tree = []
    for _, _, lbl in spans:
        if '--' in lbl:
            continue
        if BARE_NID_RE.fullmatch(lbl) and lbl not in query_nids:
            bare_in_tree.append(lbl)
    return (tf, True, bare_in_tree or None)


def _collect_blast_evidence_files(filesdir):
    """Collect BLAST score/evalue files read by nestedin13c load_blast (hgt.c:199-215)."""
    filesdir = Path(filesdir)
    if not filesdir.is_dir():
        return []
    merged_stems = set()
    merged_files = []
    legacy_candidates = []
    try:
        with os.scandir(filesdir) as it:
            for entry in it:
                name = entry.name
                if name.startswith('.'):
                    continue
                if name.endswith('_2refseq_merged'):
                    try:
                        if entry.is_file():
                            merged_stems.add(name[:-len('_2refseq_merged')])
                            merged_files.append(Path(entry.path))
                    except OSError:
                        pass
                elif name.endswith(('_2refseq_ex', '_2refseq_hmm', '_2refseq')):
                    try:
                        if entry.is_file():
                            legacy_candidates.append((name, Path(entry.path)))
                    except OSError:
                        pass
    except OSError:
        return []

    out = list(merged_files)
    for name, path in legacy_candidates:
        for suf in ('_2refseq_ex', '_2refseq_hmm', '_2refseq'):
            if name.endswith(suf):
                stem = name[:-len(suf)]
                if stem not in merged_stems:
                    out.append(path)
                break
    out.sort()
    return out


def _scan_bare_blast_file(bf, query_nids):
    bare = set()
    try:
        with bf.open('rb') as stream:
            for raw in stream:
                if raw[:1] != b'>':
                    continue
                m = BARE_BLAST_HDR_BYTES_RE.match(raw)
                if m:
                    lbl = m.group(1).decode('ascii')
                    if lbl not in query_nids:
                        bare.add(lbl)
    except OSError:
        return (bf, False, None)
    return (bf, True, bare or None)


def _rewrite_bare_tree_file(tf, bare_in_tree, merged_map):
    s2l = {lbl: merged_map[lbl] for lbl in bare_in_tree if lbl in merged_map and '--' in merged_map[lbl]}
    if not s2l:
        return 0
    text = tf.read_text()
    spans = list(leaf_spans(text))
    raw_ids = {x[2] for x in spans}
    stem = tf.name
    for suf in ('.readable.treefile', '.readable.tree', '.treefile'):
        if stem.endswith(suf):
            stem = stem[:-len(suf)]
            break
    q_arg = stem if stem in raw_ids else None
    rendered, _ = render_unique(text.strip(), s2l, query=q_arg)
    _atomic_write_text(tf, rendered + '\n')
    return 1


def backfill_bare_tree_leaves(
    treedir,
    dbid_path,
    dbpath,
    qid_path=None,
    rewrite_trees=True,
    threads=1,
    filesdir=None,
):
    """Backfill unmapped bare n_\\d+@@taxid IDs from trees AND filesdir/*_2refseq* into Database_sequences_id.txt.

    Preserves existing 3-term mappings and skips query target IDs mapped in Query_sequences_id.txt.
    Performs zero Database_sequences_id.txt and taxonomy I/O when no bare n_\\d+@@taxid IDs exist.
    """
    treedir = Path(treedir) if treedir else None
    filesdir_p = Path(filesdir) if filesdir else None
    dbid_path = Path(dbid_path) if dbid_path else None
    stats = {
        'trees_scanned': 0,
        'trees_updated': 0,
        'blast_files_scanned': 0,
        'bare_nids_backfilled': 0,
    }
    if dbid_path is None:
        return stats
    has_treedir = bool(treedir is not None and treedir.is_dir())
    has_filesdir = bool(filesdir_p is not None and filesdir_p.is_dir())
    if not has_treedir and not has_filesdir:
        return stats

    tree_files = sorted(
        p for p in treedir.iterdir()
        if not p.name.startswith('._')
        and p.name.endswith(('.treefile', '.readable.tree', '.readable.treefile'))
        and p.is_file()
    ) if has_treedir else []

    blast_files = _collect_blast_evidence_files(filesdir_p) if has_filesdir else []
    if not tree_files and not blast_files:
        return stats

    query_nids = set()
    query_nid_to_long = {}
    if qid_path and Path(qid_path).is_file():
        with Path(qid_path).open() as f:
            for line in f:
                if not line.strip() or line.startswith('#'):
                    continue
                cols = line.rstrip('\n').split('\t')
                if cols and cols[0] and len(cols) >= 2 and cols[1]:
                    query_nids.add(cols[0])
                    if '--' in cols[1]:
                        query_nid_to_long[cols[0]] = cols[1]

    workers = min(max(1, int(threads or 1)), 16)
    all_bare_seen = set()
    trees_with_bare = []
    if tree_files:
        if len(tree_files) >= 64 and workers > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for start in range(0, len(tree_files), 256):
                    batch = tree_files[start:start + 256]
                    for tf, ok, bare_in_tree in pool.map(lambda p: _scan_bare_tree_file(p, query_nids), batch):
                        if not ok:
                            continue
                        stats['trees_scanned'] += 1
                        if bare_in_tree:
                            all_bare_seen.update(bare_in_tree)
                            trees_with_bare.append((tf, bare_in_tree))
        else:
            for tf in tree_files:
                tf, ok, bare_in_tree = _scan_bare_tree_file(tf, query_nids)
                if not ok:
                    continue
                stats['trees_scanned'] += 1
                if bare_in_tree:
                    all_bare_seen.update(bare_in_tree)
                    trees_with_bare.append((tf, bare_in_tree))

    if blast_files:
        if len(blast_files) >= 64 and workers > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for start in range(0, len(blast_files), 512):
                    batch = blast_files[start:start + 512]
                    for _bf, ok, bare_in_blast in pool.map(lambda p: _scan_bare_blast_file(p, query_nids), batch):
                        if not ok:
                            continue
                        stats['blast_files_scanned'] += 1
                        if bare_in_blast:
                            all_bare_seen.update(bare_in_blast)
        else:
            for bf in blast_files:
                _bf, ok, bare_in_blast = _scan_bare_blast_file(bf, query_nids)
                if not ok:
                    continue
                stats['blast_files_scanned'] += 1
                if bare_in_blast:
                    all_bare_seen.update(bare_in_blast)

    if not all_bare_seen and not trees_with_bare:
        return stats

    existing_lines = []
    existing_map = {}
    if dbid_path.is_file():
        with dbid_path.open() as f:
            for raw in f:
                line = raw.rstrip('\n')
                if not line.strip():
                    continue
                cols = line.split('\t')
                nid = cols[0].strip()
                val = cols[1].strip() if len(cols) >= 2 else ''
                existing_lines.append((nid, val, line))
                if val:
                    existing_map[nid] = val

    needed_bare = {
        lbl for lbl in all_bare_seen
        if not existing_map.get(lbl, '') or '--' not in existing_map.get(lbl, '')
    }
    if not needed_bare and not (rewrite_trees and trees_with_bare):
        return stats

    backfilled = {}
    if needed_bare:
        parent, rank, names = load_taxdump_maps(dbpath)
        if parent:
            for lbl in sorted(needed_bare):
                backfilled[lbl] = format_bare_nid_3term(lbl, parent, rank, names)

    if backfilled:
        out_lines = []
        emitted = set()
        for nid, val, orig_line in existing_lines:
            if nid in backfilled and (not val or '--' not in val):
                out_lines.append('%s\t%s' % (nid, backfilled[nid]))
                emitted.add(nid)
            else:
                out_lines.append(orig_line)
                emitted.add(nid)
        for nid in sorted(backfilled):
            if nid not in emitted:
                out_lines.append('%s\t%s' % (nid, backfilled[nid]))
        _atomic_write_text(dbid_path, '\n'.join(out_lines) + ('\n' if out_lines else ''))
        stats['bare_nids_backfilled'] = len(backfilled)

    if rewrite_trees and trees_with_bare:
        merged_map = dict(existing_map)
        merged_map.update(backfilled)
        merged_map.update(query_nid_to_long)
        if len(trees_with_bare) >= 64 and workers > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for start in range(0, len(trees_with_bare), 256):
                    batch = trees_with_bare[start:start + 256]
                    stats['trees_updated'] += sum(
                        pool.map(lambda item: _rewrite_bare_tree_file(item[0], item[1], merged_map), batch)
                    )
        else:
            for tf, bare_in_tree in trees_with_bare:
                stats['trees_updated'] += _rewrite_bare_tree_file(tf, bare_in_tree, merged_map)

    return stats


def _stat_sig(path):
    try:
        st = Path(path).stat()
        return [st.st_size, st.st_mtime_ns]
    except OSError:
        return None


def write_bare_backfill_receipt(workdir, stats, source='backfill'):
    w = Path(workdir)
    payload = {
        'schema': BARE_BACKFILL_SCHEMA,
        'source': source,
        'dbid_sig': _stat_sig(w / 'Database_sequences_id.txt'),
        'treedir_sig': _stat_sig(w / 'treedir'),
        'filesdir_sig': _stat_sig(w / 'filesdir'),
        'stats': dict(stats or {}),
    }
    _atomic_write_text(w / BARE_BACKFILL_RECEIPT, json.dumps(payload, sort_keys=True, indent=2) + '\n')


def is_bare_backfill_receipt_valid(workdir, required_source=None):
    w = Path(workdir)
    rp = w / BARE_BACKFILL_RECEIPT
    if not rp.is_file():
        return False
    try:
        data = json.loads(rp.read_text())
    except (OSError, ValueError):
        return False
    if data.get('schema') != BARE_BACKFILL_SCHEMA:
        return False
    if required_source and data.get('source') != required_source:
        return False
    dbid_sig = _stat_sig(w / 'Database_sequences_id.txt')
    if dbid_sig is None or data.get('dbid_sig') != dbid_sig:
        return False
    if data.get('treedir_sig') != _stat_sig(w / 'treedir'):
        return False
    if data.get('filesdir_sig') != _stat_sig(w / 'filesdir'):
        return False
    return True


def ensure_global_bare_nid_backfill(workdir, dbpath, threads=1, rewrite_trees=True, source='shard_guard'):
    """Ensure <workdir>/Database_sequences_id.txt has been backfilled across treedir + filesdir ONCE.

    Shard workers invoke this before launching nestedin13c:
    - When `family_flow` prepare or an earlier worker already wrote `.bare_nid_backfill.json`,
      returns in O(1) (3 stat calls, zero file scans).
    - On an unprepared legacy workdir, coordinates via `.bare_nid_backfill.lock` so at most
      one worker scans `treedir` + `filesdir/*_2refseq*` and writes the receipt.
    """
    w = Path(workdir)
    if is_bare_backfill_receipt_valid(w):
        return {'trees_scanned': 0, 'trees_updated': 0, 'blast_files_scanned': 0, 'bare_nids_backfilled': 0, 'cached': True}

    w.mkdir(parents=True, exist_ok=True)
    lock_path = w / '.bare_nid_backfill.lock'
    with lock_path.open('a') as lf:
        fcntl.flock(lf.fileno(), fcntl.LOCK_EX)
        try:
            if is_bare_backfill_receipt_valid(w):
                return {'trees_scanned': 0, 'trees_updated': 0, 'blast_files_scanned': 0, 'bare_nids_backfilled': 0, 'cached': True}
            dbid_p = w / 'Database_sequences_id.txt'
            if not dbid_p.is_file():
                dbid_p.write_text('')
            stats = backfill_bare_tree_leaves(
                w / 'treedir',
                dbid_p,
                dbpath,
                qid_path=w / 'Query_sequences_id.txt',
                rewrite_trees=rewrite_trees,
                threads=threads,
                filesdir=w / 'filesdir',
            )
            write_bare_backfill_receipt(w, stats, source=source)
            stats['cached'] = False
            return stats
        finally:
            fcntl.flock(lf.fileno(), fcntl.LOCK_UN)


def render_unique(text, names, query=None, protected=(), reserved_labels=()):
    spans = list(leaf_spans(text))
    ids = [x[2] for x in spans]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate source tree identifiers; cannot infer identity')
    if query is not None and ids.count(query) != 1:
        raise ValueError('Expected exactly one source query identifier')
    protected = set(protected) | {query}
    labels = {sid: names.get(sid, sid) for sid in ids}
    counts = Counter(labels.values())
    aliases = []
    reserved_labels = set(reserved_labels)
    reserved = set(labels.values()) | reserved_labels
    for sid in ids:
        original = labels[sid]
        if sid in protected or (counts[original] < 2 and original not in reserved_labels):
            continue
        # Keep the lineage and terminal taxonomy ID. The explicit reference
        # suffix distinguishes a database occurrence from the input query.
        prefix, sep, taxid = original.rpartition('@@')
        tag = re.sub(r'[^A-Za-z0-9_]', '_', sid.split('@@')[0])
        alias = (prefix if sep else original) + '__ref_' + tag
        alias += ('@@' + taxid) if sep else ''
        if alias in reserved:
            alias = alias.rsplit('@@', 1)[0] + '_' + hashlib.sha256(sid.encode()).hexdigest()[:16] + (('@@' + taxid) if sep else '')
        if alias in reserved:
            raise ValueError('Cannot make an unambiguous reference label')
        reserved.add(alias)
        labels[sid] = alias
        aliases.append(dict(source_id=sid, original_label=original, output_label=alias))
    if len(set(labels.values())) != len(ids):
        raise ValueError('Duplicate output labels')
    rendered = text
    for start, end, sid in reversed(spans):
        rendered = rendered[:start] + quote_label(labels[sid]) + rendered[end:]
    return rendered, dict(schema=1, policy='unique-source-tip-labels-v1',
                         query_source_id=query, aliases=aliases,
                         leaves=len(ids), topology_and_branch_lengths_unchanged=True,
                         evidence='Reference suffix distinguishes source records; no sequence deduplication or new biological inference.')
