"""Conservative direction screening against a partially resolved NCBI backbone.

This is a bounded, single-transfer topology screen, NOT a DTL likelihood model.
All edge rootings are examined. Unrepresented taxa are not scored as gene losses.
Only inter-lineage transfers between disjoint taxonomic ranges are considered.
No timeline values enter the direction calculation. See markdown/HGT_DIRECTION.md.
"""
from __future__ import annotations

import csv
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import re
import tempfile

METHOD = 'ncbi-single-transfer-v2'
MAX_LEAVES = 96
EXTRA_COLUMNS = [
    'DirectionMethod', 'DirectionStatus', 'DirectionReason',
    'QueryNode', 'PartnerNode', 'DonorTaxid', 'ReceptorTaxid',
    'ReferenceTree', 'DirectionEvidence', 'DNtimeSource', 'RNtimeSource',
    'DonorRepresentative', 'TimeConstraintStatus',
    'GeneTreeSimplified', 'OriginalLeafCount', 'SimplifiedLeafCount',
]


def taxid_of(label):
    m = re.search(r'@@(\d+)(?:$|[\s\]])', label)
    return m.group(1) if m else None


class Taxonomy:
    def __init__(self, parent=None, rank=None, names=None, merged=None, ages=None):
        self.parent = parent or {}
        self.rank = rank or {}
        self.names = names or {}
        self.merged = merged or {}
        self.ages = ages or {}
        self._paths = {}

    @classmethod
    def load(cls, dbpath):
        base = Path(dbpath)
        if (base / 'routinedatabase').is_dir():
            base /= 'routinedatabase'
        td = base / 'taxdump'
        if not td.is_dir():
            td = base / 'taxonomy'
        obj = cls()
        with (td / 'nodes.dmp').open() as f:
            for line in f:
                p = [x.strip() for x in line.split('|')]
                if len(p) >= 3:
                    obj.parent[p[0]], obj.rank[p[0]] = p[1:3]
        if (td / 'merged.dmp').is_file():
            with (td / 'merged.dmp').open() as f:
                for line in f:
                    p = [x.strip() for x in line.split('|')]
                    if len(p) >= 2:
                        obj.merged[p[0]] = p[1]
        obj.names_file = td / 'names.dmp'
        obj.source = str(td.resolve())
        timeline = base / 'TimeLine.txt'
        if timeline.is_file():
            with timeline.open() as f:
                for line in f:
                    p = line.rstrip('\n').split('\t')
                    if len(p) < 4:
                        continue
                    try:
                        age = float(p[3])
                    except ValueError:
                        continue
                    if math.isfinite(age) and age >= 0:
                        obj.ages[p[2].strip()] = age
        return obj

    def canonical(self, tid):
        seen = set()
        while tid in self.merged:
            if tid in seen:
                raise ValueError('merged_taxid_cycle')
            seen.add(tid)
            tid = self.merged[tid]
        if tid not in self.parent:
            raise ValueError('unknown_taxid:' + str(tid))
        return tid

    def path(self, tid):
        tid = self.canonical(tid)
        if tid in self._paths:
            return self._paths[tid]
        result, seen = [], set()
        cur = tid
        while True:
            if cur in seen or cur not in self.parent:
                raise ValueError('invalid_taxonomy_path:' + tid)
            seen.add(cur)
            result.append(cur)
            parent = self.parent[cur]
            if parent == cur:
                if cur != '1':
                    raise ValueError('disconnected_taxonomy:' + tid)
                break
            cur = parent
        self._paths[tid] = tuple(reversed(result))
        return self._paths[tid]

    def lca(self, tids):
        paths = [self.path(t) for t in set(tids)]
        if not paths:
            raise ValueError('empty_taxon_set')
        common = paths[0]
        for p in paths[1:]:
            i = 0
            while i < min(len(common), len(p)) and common[i] == p[i]:
                i += 1
            common = common[:i]
        if not common:
            raise ValueError('disconnected_taxonomy')
        return common[-1]

    def boundary(self, tid):
        """Genus where available, family otherwise; retain higher/no-rank nodes."""
        path = self.path(tid)
        for rank in ('genus', 'family'):
            for t in reversed(path):
                if self.rank.get(t) == rank:
                    return t
        for t in reversed(path):
            if self.rank.get(t) not in ('species', 'subspecies', 'strain', 'isolate'):
                return t
        return path[0]

    def disjoint(self, a, b):
        return a not in self.path(b) and b not in self.path(a)

    def load_names(self, tids):
        wanted = {t for tid in tids for t in self.path(tid)}
        if hasattr(self, 'names_file') and self.names_file.is_file():
            with self.names_file.open() as f:
                for line in f:
                    p = [x.strip() for x in line.split('|')]
                    if len(p) >= 4 and p[0] in wanted and p[3] == 'scientific name':
                        self.names[p[0]] = p[1]

    def display(self, tid):
        # Keep the domain/phylum prefixes expected by existing reports.
        path = self.path(tid)
        levels = [t for t in path if self.rank.get(t) in
                  ('domain', 'superkingdom', 'kingdom', 'phylum')]
        if tid not in levels:
            levels.append(tid)
        return '.'.join(self.names.get(t, 'taxid_' + t).replace(' ', '_') for t in levels)

    def age_info(self, tid):
        """Exact annotations and bounds are distinct; never substitute/average ages."""
        path = self.path(tid)
        exact = self.ages.get(tid)
        ancestors = [self.ages[t] for t in path[:-1] if t in self.ages]
        descendants = []
        for t, age in self.ages.items():
            if t == tid:
                continue
            try:
                if tid in self.path(t):
                    descendants.append(age)
            except ValueError:
                continue
        lo = max(descendants) if descendants else None
        hi = min(ancestors) if ancestors else None
        bad = (lo is not None and hi is not None and lo > hi)
        bad |= exact is not None and ((lo is not None and exact < lo) or
                                     (hi is not None and exact > hi))
        return dict(exact_mya=None if bad else exact, lower_mya=lo, upper_mya=hi,
                    source='inconsistent' if bad else 'exact' if exact is not None else
                    'bounded' if lo is not None or hi is not None else 'missing')

    def reference(self, tids):
        """Induced genus/family backbone with species tips and soft polytomies."""
        children, masks = {}, {}
        for i, tid in enumerate(tids):
            anchor = self.boundary(tid)
            path = list(self.path(anchor))
            if tid != anchor:
                path.append(tid)
            for t in path:
                masks[t] = masks.get(t, 0) | (1 << i)
            for p, c in zip(path, path[1:]):
                children.setdefault(p, set()).add(c)
        def emit(t):
            cs = sorted(children.get(t, ()))
            if not cs:
                return 't' + t
            # Unary nodes are retained: they record the taxonomic path/no-rank nodes.
            return '(' + ','.join(emit(c) for c in cs) + ')t' + t
        return set(masks.values()), emit('1') + ';', masks


def parse_tree(text):
    """Newick parser: quoted labels, comments, lengths, and IQ-TREE support pairs."""
    # HGTstart's readable trees can contain unquoted spaces inside taxonomy
    # labels (e.g. "Bacteria--Candidatus Cloacimonadota--..."). Keep that label
    # intact; whitespace around Newick delimiters is still insignificant.
    # A readable HGTstart label ends in @@taxid. Within that label, square
    # brackets may belong to an NCBI name such as [Scytonema_hofmanni]; they
    # are not Newick comments. Outside those labels, retain comment handling.
    tokens = re.findall(r"'(?:[^']|'')*'|\"(?:[^\"]|\"\")*\"|\[[^\]]*\](?![_.@])|[^\s(),:;][^(),:;]*?@@\d+(?=\s*[:,);])|\[[^\]]*\]|[(),:;]|[^\s(),:;\[\]][^(),:;\[\]]*", text)
    tokens = [t.strip() for t in tokens if t.strip() and not
              (t.strip().startswith('[') and t.strip().endswith(']'))]
    pos, nodes = 0, []
    def label(t):
        if t[:1] in ("'", '"'):
            if len(t) < 2 or t[-1] != t[0]:
                raise ValueError('unterminated_quoted_label')
            return t[1:-1].replace(t[0] * 2, t[0])
        return t
    def node():
        nonlocal pos
        children = []
        if pos < len(tokens) and tokens[pos] == '(':
            pos += 1
            children.append(node())
            while pos < len(tokens) and tokens[pos] == ',':
                pos += 1
                children.append(node())
            if pos >= len(tokens) or tokens[pos] != ')':
                raise ValueError('malformed_newick')
            pos += 1
        name = ''
        if pos < len(tokens) and tokens[pos] not in (':', ',', ')', ';'):
            name = label(tokens[pos]); pos += 1
        if pos < len(tokens) and tokens[pos] == ':':
            pos += 1
            if pos >= len(tokens):
                raise ValueError('missing_branch_length')
            float(tokens[pos]); pos += 1
        if not children and not name:
            raise ValueError('unnamed_leaf')
        idx = len(nodes)
        nodes.append(dict(name=name, children=children))
        return idx
    root = node()
    if pos < len(tokens) and tokens[pos] == ';':
        pos += 1
    if pos != len(tokens):
        raise ValueError('multiple_or_malformed_trees')
    return nodes, root


def support_value(name):
    try:
        values = [float(x) for x in name.split('/')]
        if not values or any(not math.isfinite(v) or v < 0 or v > 100 for v in values):
            return None
        return min(v * 100 if v <= 1 else v for v in values)
    except ValueError:
        return None


def tree_graph(nodes, root, cutoff=None):
    graph = {i: {} for i in range(len(nodes))}
    leaves = {i: n['name'] for i, n in enumerate(nodes) if not n['children']}
    for p, node in enumerate(nodes):
        for c in node['children']:
            support = support_value(nodes[c]['name']) if nodes[c]['children'] else 100.0
            graph[p][c] = graph[c][p] = support
    # The Newick root is a serialization choice, not evidence for direction.
    if len(graph[root]) == 2 and root not in leaves:
        a, b = graph[root]
        supports = [s for s in (graph[root][a], graph[root][b]) if s is not None]
        support = min(supports) if supports else None
        del graph[a][root]; del graph[b][root]; del graph[root]
        graph[a][b] = graph[b][a] = support
    if cutoff is not None:
        collapse_weak_splits(graph, leaves, cutoff)
    return graph, leaves


def collapse_weak_splits(graph, leaves, cutoff):
    # Missing/weak splits cannot provide positive directional evidence.
    while True:
        edge = next(((a, b) for a in graph for b, s in graph[a].items()
                     if a < b and a not in leaves and b not in leaves and
                     (s is None or s <= 0 or s < cutoff)), None)
        if edge is None:
            break
        a, b = edge
        del graph[a][b]
        for c, s in list(graph[b].items()):
            if c == a:
                continue
            del graph[c][b]; graph[c][a] = graph[a][c] = s
        del graph[b]


def collapse_taxon_copies(graph, leaves, tids, query):
    """Contract taxonomically homogeneous branches without crossing other taxa.

    Operate on the unrooted graph: repeatedly merge same-taxon tips attached at
    one node, then suppress resulting degree-two internal nodes. This folds an
    entire pure-taxon clade from its tips inward, including copies straddling
    the arbitrary Newick root. Same-taxon tips at one polytomy can also share a
    representative without resolving that polytomy. Separated copies remain.
    """
    before = len(leaves)
    members = {v: [name] for v, name in leaves.items()}
    if len(set(tids.values())) == 1:
        keep = min(leaves, key=lambda v: (leaves[v] != query, leaves[v], v))
        names = [name for v in members for name in members[v]]
        label, tid = leaves[keep], tids[keep]
        graph.clear(); graph[keep] = {}
        leaves.clear(); leaves[keep] = label
        tids.clear(); tids[keep] = tid
        members = {keep: names}
    else:
        while True:
            changed = False
            for v in list(graph):
                # Unrooting can attach a later-numbered tip to this node.
                # It may already have been removed by an earlier merge.
                if v not in graph or v in leaves:
                    continue
                groups = {}
                for c in graph[v]:
                    if c in leaves:
                        groups.setdefault(tids[c], []).append(c)
                for group in groups.values():
                    if len(group) < 2:
                        continue
                    keep = min(group, key=lambda c: (leaves[c] != query, leaves[c], c))
                    for c in group:
                        if c == keep:
                            continue
                        members[keep].extend(members.pop(c))
                        del graph[v][c]; del graph[c]; del leaves[c]; del tids[c]
                    changed = True
            for v in list(graph):
                if v in leaves:
                    continue
                if len(graph[v]) == 1:
                    # A unary serialization root carries no biological split.
                    a = next(iter(graph[v])); del graph[a][v]; del graph[v]
                    changed = True
                elif len(graph[v]) == 2:
                    a, b = graph[v]
                    values = [s for s in (graph[v][a], graph[v][b]) if s is not None]
                    support = min(values) if values else None
                    del graph[a][v]; del graph[b][v]; del graph[v]
                    graph[a][b] = graph[b][a] = support
                    changed = True
            if not changed:
                break
    unmerged = {}
    for v, tid in tids.items():
        unmerged.setdefault(tid, []).append(leaves[v])
    return dict(method='same_taxid_homogeneous_branch_collapse',
                original_leaf_count=before, simplified_leaf_count=len(leaves),
                collapsed_copy_count=before - len(leaves),
                collapsed_groups=[dict(representative=leaves[v], taxid=tids[v],
                                       original_copies=sorted(names), includes_query=query in names)
                                  for v, names in members.items() if len(names) > 1],
                remaining_separated_copies={t: sorted(names) for t, names in unmerged.items()
                                            if len(names) > 1})


def graph_newick(graph, leaves):
    """Serialize the simplified topology and supports; no invented lengths."""
    def quote(name):
        return "'" + name.replace("'", "''") + "'"
    if len(leaves) == 1:
        return quote(next(iter(leaves.values()))) + ';'
    if len(graph) == 2:
        return '(' + ','.join(quote(leaves[v]) for v in sorted(leaves)) + ');'
    root = next(v for v in graph if v not in leaves)
    def emit(v, parent):
        if v in leaves:
            return quote(leaves[v])
        text = '(' + ','.join(emit(c, v) for c in sorted(graph[v]) if c != parent) + ')'
        support = graph[v].get(parent)
        return text + ('%g' % support if support is not None else '')
    return emit(root, None) + ';'


def compatible(a, b):
    overlap = a & b
    return not overlap or overlap == a or overlap == b


def analyze(text, query, taxonomy, cutoff=70.0, max_leaves=MAX_LEAVES):
    result = dict(method=METHOD, role='unresolved', status='unresolved', reason='',
                  donor_taxid=None, receptor_taxid=None, scenarios=[],
                  assumptions=['one inter-lineage transfer', 'homogeneous same-taxon copies collapsed',
                               'no reconciliation of separated paralogs',
                               'NCBI clades used as constraints', 'all edge rootings',
                               'unrepresented taxa not scored as losses'],
                  cutoff=cutoff)
    def finish(reason, status='unresolved'):
        result.update(reason=reason, status=status)
        return result
    try:
        cutoff = float(cutoff)
        if not math.isfinite(cutoff) or not 0 <= cutoff <= 100:
            return finish('invalid_support_cutoff')
        if 0 < cutoff <= 1:
            cutoff *= 100
        if cutoff == 0:
            # Legacy candidate screening defaults to no threshold. Positive
            # direction screening still needs a declared support threshold.
            cutoff = 70.0
        result['cutoff'] = cutoff
        nodes, root = parse_tree(text)
        graph, leaves = tree_graph(nodes, root)
        if query not in leaves.values():
            return finish('query_missing_from_tree')
        if any(taxid_of(s) is None for s in leaves.values()):
            return finish('missing_taxid_in_leaf_label')
        node_taxids = {v: taxonomy.canonical(taxid_of(s)) for v, s in leaves.items()}
        simplification = collapse_taxon_copies(graph, leaves, node_taxids, query)
        collapse_weak_splits(graph, leaves, cutoff)
        result.update(gene_tree_simplification=simplification,
                      simplified_gene_newick=graph_newick(graph, leaves))
        ids = sorted(leaves)
        labels = [leaves[i] for i in ids]
        tids = [node_taxids[i] for i in ids]
        if any(a != b and a in taxonomy.path(b) for a in set(tids) for b in set(tids)):
            return finish('overlapping_taxon_labels')
        refs, ref_newick, ref_masks = taxonomy.reference(tids)
        result.update(reference_newick=ref_newick,
                      leaf_taxids=dict(zip(labels, tids)),
                      reference_nodes={t: dict(rank=taxonomy.rank.get(t, 'no rank'),
                                              name=taxonomy.names.get(t, ''))
                                       for t in ref_masks},
                      query_taxid=tids[labels.index(query)])
        if len(set(tids)) != len(tids):
            return finish('nonmonophyletic_copies_per_taxon')
        if len(labels) > max_leaves:
            return finish('exact_screen_leaf_limit_exceeded')
        if len(labels) < 4:
            return finish('insufficient_taxon_sampling')
        bits = {node: 1 << i for i, node in enumerate(ids)}
        qbit = 1 << labels.index(query)
        full = (1 << len(ids)) - 1
        def bit_tids(mask):
            return [tid for i, tid in enumerate(tids) if mask & (1 << i)]
        clade_cache = {}
        def boundary(mask):
            if mask not in clade_cache:
                clade_cache[mask] = taxonomy.boundary(taxonomy.lca(bit_tids(mask)))
            return clade_cache[mask]
        roots = []
        for a in graph:
            for b in graph[a]:
                if a >= b:
                    continue
                clusters, events = [], []
                def walk(v, parent):
                    child_masks = [walk(c, v) for c in graph[v] if c != parent]
                    mask = bits.get(v, 0)
                    for cm in child_masks:
                        mask |= cm
                    clusters.append(mask)
                    if len(child_masks) == 2:
                        x, y = child_masks
                        events.extend(((x, y), (y, x)))
                    return mask
                x, y = walk(a, b), walk(b, a)
                events.extend(((x, y), (y, x)))
                if all(compatible(c, s) for c in clusters for s in refs):
                    return finish('gene_tree_compatible_with_taxonomic_resolution', 'taxonomy_compatible')
                roots.append((min(x, y), clusters, events))
        if any(len(graph[n]) > 3 for n in graph):
            return finish('unresolved_or_weak_gene_tree_splits')
        # Cache compatibility after pruning a potential recipient. This avoids
        # redoing the same pairwise comparisons for every possible gene-tree root.
        checked = {}
        scenarios = set()
        for root_mask, clusters, events in roots:
            for recipient, donor in events:
                if not recipient or not donor:
                    continue
                rnode, dnode = boundary(recipient), boundary(donor)
                if not taxonomy.disjoint(rnode, dnode):
                    continue
                if not all(compatible(recipient, s) for s in refs):
                    continue
                kept = full ^ recipient
                def ok(mask, subset):
                    key = (mask, subset)
                    if key not in checked:
                        checked[key] = all(compatible(mask, s & subset) for s in refs)
                    return checked[key]
                if not all(ok(c & kept, kept) and ok(c & recipient, recipient) for c in clusters):
                    continue
                role = 'asReceptor' if qbit & recipient else 'asDonor' if qbit & donor else 'uninvolved'
                scenarios.add((role, dnode, rnode, recipient, donor, root_mask))
        result['scenarios'] = [dict(role=role, donor_taxid=d, receptor_taxid=r,
                                    recipient_taxids=bit_tids(rm), donor_taxids=bit_tids(dm),
                                    root_side_taxids=bit_tids(root_mask))
                               for role, d, r, rm, dm, root_mask in sorted(scenarios)]
        result['rootings_examined'] = len(roots)
        roles = {s[0] for s in scenarios}
        if not roles:
            return finish('no_supported_single_transfer_explanation')
        if 'uninvolved' in roles:
            return finish('alternative_explanation_without_query_transfer')
        if len(roles) != 1:
            return finish('both_transfer_directions_possible')
        donor = taxonomy.lca(s[1] for s in scenarios)
        receptor = taxonomy.lca(s[2] for s in scenarios)
        if not taxonomy.disjoint(donor, receptor):
            return finish('overlapping_candidate_lineage_ranges')
        result.update(role=roles.pop(), donor_taxid=donor, receptor_taxid=receptor)
        shared_donor = full
        for scenario in scenarios:
            shared_donor &= scenario[4]
        result['donor_representative'] = next((label for i, label in enumerate(labels)
                                                if label != query and shared_donor & (1 << i)), 'NA')
        return finish('direction_agrees_across_feasible_single_transfer_scenarios', 'topology_supported')
    except (ValueError, RecursionError, KeyError) as exc:
        return finish(str(exc) or type(exc).__name__)


def atomic_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix='.' + path.name + '.', dir=str(path.parent))
    try:
        with os.fdopen(fd, 'w') as f:
            f.write(text)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def load_aliases(workpath):
    aliases = {}
    for name in ('Database_sequences_id.txt', 'Query_sequences_id.txt'):
        p = Path(workpath) / name
        if not p.is_file():
            continue
        with p.open() as f:
            for line in f:
                cols = line.rstrip('\n').split('\t')
                if len(cols) >= 2:
                    aliases[cols[0]] = cols[1]
    return aliases


def assess_info_file(info_path, workpath, parent_dir, dbpath, cutoff=70.0, **direction_opts):
    """Run once in the global pass, before annotations; preserve the 12-column ABI."""
    from .native_direction import ingest_native_info
    if ingest_native_info(info_path, workpath, dbpath=dbpath, **direction_opts):
        return
    info_path = Path(info_path)
    if not info_path.is_file():
        return
    with info_path.open() as f:
        rows = list(csv.reader(f, delimiter='\t'))
    if len(rows) < 2:
        return
    header, records = rows[0], [r for r in rows[1:] if r and not r[0].startswith('#')]
    if not records:
        return
    # Preserve the first candidate input; reassessing our own output must not
    # replace the original candidate roles. Hashes identify subsequent inputs.
    candidate_backup = info_path.with_suffix('.nested_candidates.txt')
    if not candidate_backup.exists():
        atomic_text(candidate_backup, info_path.read_text())
    input_sha256 = hashlib.sha256(info_path.read_bytes()).hexdigest()
    aliases = load_aliases(workpath)
    by_gene = {}
    for r in records:
        by_gene.setdefault(r[0], []).append(r)
    # Index filenames, not every protein in the database. Canonical original
    # trees take precedence; candidate copies are used only when originals lack.
    tree_index = {}
    bases = list(dict.fromkeys([Path(workpath), Path(parent_dir)]))
    dirs = []
    for base in bases:
        if base.is_dir():
            dirs.extend(p for p in base.iterdir() if p.is_dir() and
                        (p.name == 'treedir' or p.name.startswith('treedir.case') or
                         ('.From' in p.name and p.name.endswith('.trees'))))
            for shard_holder in ('.step3_shards', '.shard_work'):
                sbase = base / shard_holder
                if sbase.is_dir():
                    case_dirs = sorted(
                        (p for p in sbase.iterdir() if p.is_dir() and p.name.startswith('case') and p.name[4:].isdigit()),
                        key=lambda p: int(p.name[4:]),
                    )
                    for cdir in case_dirs:
                        dirs.extend(p for p in cdir.iterdir() if p.is_dir() and
                                    (p.name == 'treedir' or ('.From' in p.name and p.name.endswith('.trees'))))
            if (base / 'treedir').is_dir():
                dirs.extend(p for p in (base / 'treedir').iterdir() if p.is_dir() and
                            ('.From' in p.name and p.name.endswith('.trees')))
    dirs.sort(key=lambda p: ('.From' in p.name, str(p)))
    for directory in dirs:
        for p in sorted(directory.glob('*.treefile')):
            stem = p.name[:-9]
            key = aliases.get(stem, stem)
            tree_index.setdefault(key, []).append(p)
    texts = {}
    for gene in by_gene:
        candidates = tree_index.get(gene, [])
        if candidates:
            # Ambiguous conflicting copies are not silently picked by filename.
            originals = [p for p in candidates if '.From' not in p.parent.name]
            candidates = originals or candidates
            variants = {p.read_text().strip() for p in candidates}
            if len(variants) == 1:
                texts[gene] = (variants.pop(), candidates[0])
    wanted = set()
    for text, _ in texts.values():
        wanted.update(re.findall(r'@@(\d+)', text))
    taxonomy, tax_error = None, None
    try:
        taxonomy = Taxonomy.load(dbpath)
        valid = []
        for tid in wanted:
            try:
                taxonomy.path(tid); valid.append(tid)
            except ValueError:
                pass
        taxonomy.load_names(valid)
    except (OSError, ValueError, TypeError) as exc:
        tax_error = 'taxonomy_unavailable:' + str(exc)
    outdir = Path(workpath) / 'HGT_direction'
    outdir.mkdir(exist_ok=True)
    audit_rows = []
    for gene, gene_rows in by_gene.items():
        result = dict(method=METHOD, role='unresolved', status='unresolved',
                      reason=tax_error or 'missing_or_conflicting_gene_tree', scenarios=[])
        if taxonomy is not None and gene in texts:
            text, tree_path = texts[gene]
            # Resolve tree leaves using the same per-run ID map as nestedin13c.
            try:
                nodes, root = parse_tree(text)
                def emit(v):
                    n = nodes[v]
                    name = aliases.get(n['name'], n['name']) if not n['children'] else n['name']
                    name = "'" + name.replace("'", "''") + "'" if name else ''
                    return ('(' + ','.join(emit(c) for c in n['children']) + ')' if n['children'] else '') + name
                result = analyze(emit(root) + ';', gene, taxonomy, cutoff)
            except (ValueError, RecursionError) as exc:
                result['reason'] = 'invalid_gene_tree:' + str(exc)
            result['source_tree'] = str(tree_path)
            result['source_sha256'] = hashlib.sha256(text.encode()).hexdigest()
            result['taxonomy_source'] = taxonomy.source
        key = hashlib.sha256(gene.encode()).hexdigest()[:20]
        evidence = outdir / (key + '.json')
        reference = outdir / (key + '.reference.nwk')
        simplified = outdir / (key + '.gene.simplified.nwk')
        if result.get('reference_newick'):
            atomic_text(reference, result['reference_newick'] + '\n')
        if result.get('simplified_gene_newick'):
            atomic_text(simplified, result['simplified_gene_newick'] + '\n')
        def named(tid):
            try:
                return taxonomy.display(taxonomy.boundary(tid)) if taxonomy and tid else 'NA'
            except ValueError:
                return 'NA'
        donor, receptor = result.get('donor_taxid'), result.get('receptor_taxid')
        dinfo = taxonomy.age_info(donor) if donor else dict(source='missing', exact_mya=None)
        rinfo = taxonomy.age_info(receptor) if receptor else dict(source='missing', exact_mya=None)
        result.update(donor_age=dinfo, receptor_age=rinfo)
        result['candidate_input_sha256'] = input_sha256
        result['time_constraint_status'] = 'not_evaluated_taxonomic_ages_only'
        atomic_text(evidence, json.dumps(result, ensure_ascii=False, indent=2) + '\n')
        for r in gene_rows:
            if len(r) < 12:
                r.extend(['NA'] * (12 - len(r)))
            # These neutral nodes describe the original candidate sides, even
            # when no scientifically supportable arrow can be assigned.
            partner = named(taxid_of(r[6].split(',')[0]))
            query_node = named(taxid_of(gene))
            r[1] = result['role']
            r[2] = taxonomy.display(donor) if donor else 'NA'
            r[3] = str(dinfo['exact_mya']) if dinfo['exact_mya'] is not None else 'NA'
            r[4] = taxonomy.display(receptor) if receptor else 'NA'
            r[5] = str(rinfo['exact_mya']) if rinfo['exact_mya'] is not None else 'NA'
            audit_rows.append([gene, r[11], METHOD, result['status'], result['reason'],
                               query_node, partner, donor or 'NA', receptor or 'NA',
                               str(reference.relative_to(workpath)) if result.get('reference_newick') else 'NA',
                               str(evidence.relative_to(workpath)), dinfo['source'], rinfo['source'],
                               result.get('donor_representative', 'NA'), result['time_constraint_status'],
                               str(simplified.relative_to(workpath)) if result.get('simplified_gene_newick') else 'NA',
                               str(result.get('gene_tree_simplification', {}).get('original_leaf_count', 'NA')),
                               str(result.get('gene_tree_simplification', {}).get('simplified_leaf_count', 'NA'))])
    # Keep annotations at their legacy positions. Metadata is joined by gene
    # and NodeLevel only when the final report is written.
    atomic_text(info_path, '\n'.join('\t'.join(r) for r in [header] + records) + '\n')
    atomic_text(Path(workpath) / 'HGT_direction_info.tsv',
                '\n'.join('\t'.join(r) for r in [['#GeneName', 'NodeLevel'] + EXTRA_COLUMNS] + audit_rows) + '\n')
    counts = Counter(r[3] for r in audit_rows)
    print('[direction] evaluated %d genes against the local NCBI backbone; rows: %s' %
          (len(by_gene), ', '.join('%s=%d' % item for item in sorted(counts.items()))))


def append_direction_columns(final_file, workpath):
    from .native_direction import CORE, SCORE_COLUMNS, core_key
    audit = Path(workpath) / 'HGT_direction_info.tsv'
    if not audit.is_file() or not Path(final_file).is_file():
        return
    with open(final_file, encoding='utf-8', errors='replace') as f:
        rows = list(csv.reader(f, delimiter='\t'))
    if not rows:
        return
    header = rows[0]
    lookup = {c.lstrip('#'): i for i, c in enumerate(header)}
    if 'GeneName' not in lookup or 'NodeLevel' not in lookup:
        return

    # Collect only the target keys present in final_file so huge audit tables stream in O(1) memory
    want_gnl = set()
    want_core = set()
    for row in rows[1:]:
        if len(row) > max(lookup['GeneName'], lookup['NodeLevel']):
            want_gnl.add((row[lookup['GeneName']], row[lookup['NodeLevel']]))
        raw = [row[lookup[c]] if c in lookup and lookup[c] < len(row) else 'NA' for c in CORE]
        want_core.add(core_key(raw))
        if 'CoreKey' in lookup and lookup['CoreKey'] < len(row) and row[lookup['CoreKey']]:
            want_core.add(row[lookup['CoreKey']])

    index = {}
    by_core = {}
    extra = []
    with audit.open(encoding='utf-8', errors='replace') as f:
        reader = csv.reader(f, delimiter='\t')
        audit_hdr = next(reader, None)
        if not audit_hdr:
            return
        extra = audit_hdr[2:]
        core_col_pos = (extra.index('CoreKey') + 2) if 'CoreKey' in extra else -1
        for r in reader:
            if len(r) < 2:
                continue
            gnl = (r[0], r[1])
            ck = r[core_col_pos] if (core_col_pos >= 0 and core_col_pos < len(r)) else ''
            if (gnl in want_gnl) or (ck and ck in want_core):
                d = dict(zip(extra, r[2:]))
                if gnl in want_gnl:
                    index[gnl] = d
                if ck and ck in want_core:
                    by_core[ck] = d
    for col in extra:
        if col not in lookup:
            lookup[col] = len(header); header.append(col)
    for row in rows[1:]:
        row.extend(['NA'] * (len(header) - len(row)))
        if by_core:
            raw = [row[lookup[c]] if c in lookup else 'NA' for c in CORE]
            existing_key = row[lookup['CoreKey']] if 'CoreKey' in lookup else ''
            values = by_core.get(existing_key, by_core.get(core_key(raw), {}))
        else:
            values = index.get((row[lookup['GeneName']], row[lookup['NodeLevel']]), {})
        for col in extra:
            row[lookup[col]] = values.get(col, 'NA')
        if values.get('CandidateDirectionConflict') == 'yes':
            for col in ('DonorNode', 'DNtime', 'ReceptorNode', 'RNtime', 'DonorTaxid', 'ReceptorTaxid', 'DonorRepresentative', 'DirectionScore'):
                if col in lookup: row[lookup[col]] = 'NA'
            row[lookup['Role']] = 'unresolved'
            row[lookup['DirectionStatus']] = 'unresolved'
            row[lookup['DirectionReason']] = 'conflicting_candidate_directions'
            row[lookup['DirectionPreference']] = 'unresolved'
            row[lookup['DNtimeSource']] = row[lookup['RNtimeSource']] = 'unresolved'
    # Two explicit columns immediately after Role, keeping the role token exact.
    if (by_core or all(c in lookup for c in SCORE_COLUMNS)) and 'Role' in lookup:
        order = [i for i, c in enumerate(header) if c not in SCORE_COLUMNS]
        pos = order.index(lookup['Role']) + 1
        order[pos:pos] = [lookup[c] for c in SCORE_COLUMNS]
        rows = [[r[i] for i in order] for r in rows]
    atomic_text(final_file, '\n'.join('\t'.join(r) for r in rows) + '\n')
