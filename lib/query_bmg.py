"""Worker for the pinned REvolutionH-tl runtime. Import it once per case."""
import json
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict


def representative_plan(groups, best, qualified, max_tips=3):
    """Only directly and unambiguously supported pairs can share evidence."""
    partners = defaultdict(set)
    for a, b in best:
        partners[a, b.rsplit('@@', 1)[1]].add(b)
    def similarity(a, b):
        if (partners[a, b.rsplit('@@', 1)[1]] != {b}
                or partners[b, a.rsplit('@@', 1)[1]] != {a}):
            return 0
        return min(qualified.get((a,b), 0), qualified.get((b,a), 0))

    parts, tree_queries, tree_source = [], {}, {}
    for clade in groups:
        subgroups = []
        for n in clade:
            for group in subgroups:
                if all(similarity(n, member) for member in group):
                    group.append(n)
                    break
            else:
                subgroups.append([n])
        for group in subgroups:
            reps = [group[0]]
            while len(reps) < min(max_tips, len(group)):
                # Include the sequence least similar to its nearest selected tip.
                reps.append(min((n for n in group if n not in reps),
                                key=lambda n: max(similarity(n, r) for r in reps)))
            parts.append(group)
            tree_queries[group[0]] = reps
            for n in group:
                tree_source[n] = n if n in reps else max(reps, key=lambda r: similarity(n, r))
    return dict(groups=parts, tree_queries=tree_queries, tree_source=tree_source)


def infer(members, hits, qualified=None, max_tips=3):
    def decision(result, best):
        if qualified is not None:
            result['orthology_groups'] = result['groups']
            result.update(representative_plan(result['groups'], best, qualified, max_tips))
        return result

    if not hits:
        return decision(dict(status='no_cross_species_hit', tree=None, groups=[[n] for n in members]), [])
    if len(members) == 2 and len({(h[0], h[1]) for h in hits}) == 2:
        leaves = [n + '[&&NHX:species=' + n.rsplit('@@', 1)[1] + ']' for n in members]
        return decision(dict(status='two_target_best_hit', inferred=members, groups=[members],
                             tree='(' + ','.join(leaves) + ')S;'), [(h[0], h[1]) for h in hits])
    import networkx as nx
    import pandas as pd
    from revolutionhtl.hug_free import build_graph, get_augmented_tree
    from revolutionhtl.in_out import create_cBMG
    from revolutionhtl.nhx_tools import get_nhx
    from revolutionhtl.parse_prt import normalize_table, select_best_hits

    df = pd.DataFrame(hits, columns=['Query_accession','Target_accession','Target_length','Bit_score'])
    for side in ('Query', 'Target'):
        df[side + '_species'] = df[side + '_accession'].map(lambda n: n.rsplit('@@', 1)[1])
    selected = select_best_hits(normalize_table(df, 'target'), 0.95)
    graph = create_cBMG(selected)
    ordered = sorted(graph, key=lambda v: graph.nodes[v]['accession'])
    graph = nx.relabel_nodes(graph, {node: i for i, node in enumerate(ordered)})
    random.seed(0)
    import numpy as np
    np.random.seed(0)
    _, raw = build_graph(graph, color_attr='species')
    tree = get_augmented_tree(raw, 'accession', 'species')
    # Each maximal clade containing only S nodes has pairwise orthologous leaves.
    # Split at D nodes. Do not merge unresolved/no-hit members into a clade.
    clean = {}
    for node in reversed(list(nx.topological_sort(tree))):
        event = tree.nodes[node]['accession']
        clean[node] = not tree[node] or (event == 'S' and all(clean[c] for c in tree[node]))
    groups = []
    inferred = set()
    pending = [tree.root]
    order = {n:i for i,n in enumerate(members)}
    while pending:
        node = pending.pop()
        if not clean[node]:
            pending.extend(tree[node])
            continue
        leaves = [tree.nodes[x]['accession'] for x in nx.dfs_preorder_nodes(tree, node) if not tree[x]]
        leaves.sort(key=order.__getitem__)
        inferred.update(leaves)
        groups.append(leaves)
    groups.extend([n] for n in members if n not in inferred)
    groups.sort(key=lambda part: order[part[0]])
    return decision(dict(status='inferred', inferred=sorted(inferred), tree=get_nhx(tree, name_attr='accession'),
                         groups=groups), zip(selected.Query_accession, selected.Target_accession))


def mmseqs_pairs(spec, fasta, tmp, count):
    """Exact aligned identity and two-sided coverage from MMseqs, per pair."""
    out = tmp/'mmseqs.tsv'
    cmd = [spec['mmseqs'], 'easy-search', fasta, fasta, out, tmp/'mmseqs-work',
           '-a', '1', '--alignment-mode', '3', '--seq-id-mode', '0', '--max-seqs', str(count),
           '--threads', str(spec['threads']), '-v', '1',
           '--format-output', 'query,target,nident,alnlen,qlen,tlen,qstart,qend,tstart,tend']
    subprocess.run(cmd, check=True, pass_fds=tuple(spec.get('lock_fds', ())))
    with out.open() as stream:
        for line in stream:
            a, b, *numbers = line.split()
            if a == b:
                continue
            same, length, qlen, tlen, qs, qe, ts, te = map(int, numbers)
            yield a, b, same / length, min((qe-qs+1) / qlen, (te-ts+1) / tlen)


def batch(folder, spec, families):
    """One DIAMOND database/search per batch; keep only directed within-HOG hits."""
    owners = {n:gid for gid, members in families for n in members}
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        tmp = Path(tmp)
        fasta = tmp/'queries.faa'
        with fasta.open('w') as out:
            for n in owners:
                with (Path(spec['files'])/n).open() as src:
                    header = next(src)
                    if not header.startswith('>'):
                        raise ValueError('Invalid FASTA for ' + n)
                    out.write('>' + n + '\n')
                    shutil.copyfileobj(src, out)
        db = tmp/'queries'
        threads = str(spec['threads'])
        locks = tuple(spec.get('lock_fds', ()))
        subprocess.run([spec['diamond'], 'makedb', '--quiet', '-p', threads, '--in', fasta, '-d', db],
                       check=True, pass_fds=locks)
        by_family = defaultdict(list)
        qualified = defaultdict(dict)
        policy = spec.get('representative_policy')
        cmd = [spec['diamond'], 'blastp', '--dbsize', str(spec['dbsize']), '--quiet', '-p', threads, '-q', fasta, '-d', db,
               '-e', '1e-5', '--id', '25', '--query-cover', '50', '--subject-cover', '50',
               '-k', '0', '-f', '6', 'qseqid', 'sseqid', 'slen', 'bitscore']
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, pass_fds=locks) as proc:
            for line in proc.stdout:
                a, b, length, bits = line.rstrip().split('\t')
                if owners[a] == owners[b] and a.rsplit('@@',1)[1] != b.rsplit('@@',1)[1]:
                    by_family[owners[a]].append((a,b,int(length),float(bits)))
            if proc.wait():
                raise subprocess.CalledProcessError(proc.returncode, cmd)
        if policy:
            for a, b, identity, cover in mmseqs_pairs(spec, fasta, tmp, len(owners)):
                if owners[a] == owners[b] and identity >= policy['identity'] and cover >= policy['coverage']:
                    qualified[owners[a]][a, b] = identity
    for gid, members in families:
        result = infer(members, by_family.pop(gid, []), qualified.pop(gid, {}) if policy else None,
                       policy['max_tips'] if policy else 1)
        (folder/(gid+'.json')).write_text(json.dumps(result))


def main(path):
    from importlib.metadata import version
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from profile_search import extensions
    package = extensions(Path(__file__).resolve().parents[1])/'revolutionhtl-2.0.1'
    sys.path.insert(0, str(package))
    if version('revolutionhtl') != '2.0.1':
        raise ValueError('Expected the REvolutionH-tl 2.0.1 runtime at ' + str(package))
    if str(path) == '--check-version':
        from revolutionhtl.hug_free import build_graph
        print(version('revolutionhtl'))
        return
    spec = json.loads(path.read_text())
    families = []
    size = 0
    for gid, members in spec['families'].items():
        if families and size + len(members) > 512:
            batch(path.parent, spec, families)
            families, size = [], 0
        families.append((gid, members))
        size += len(members)
    if families:
        batch(path.parent, spec, families)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
