"""Query-only BMG inference within OMA HOGs. A case owns its temporary files."""
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess

import runtime_bootstrap
from storage_cleanup import digest

VERSION = '2.0.1'
PACKAGE = Path(__file__).resolve().parents[1]


def database_info(args, rows):
    db = Path(getattr(args, 'omamer_db', None) or Path(args.db) / 'routinedatabase/oma/omamerdb.h5')
    release = None
    if db.is_file():
        if runtime_bootstrap.has_bundled_runtime(PACKAGE):
            _, runtime = runtime_bootstrap.load(PACKAGE)
            oma_py = runtime['OMAmer Python']
        else:
            import sys
            oma_py = sys.executable
        code = ("import sys,tables; f=tables.open_file(sys.argv[1]); "
                "v=getattr(f.root._v_attrs,'oma_version',''); "
                "print(v.decode() if isinstance(v,bytes) else v); f.close()")
        release = subprocess.check_output([oma_py, '-c', code, db], text=True).strip()
    wanted = {r[0] for r in rows if len(r) < 10 or r[9] == 'TARGET'}
    residues = 0
    selected = False
    with (Path(args.workdir) / 'filesdir/all.faa').open() as fasta:
        for line in fasta:
            if line.startswith('>'):
                selected = line[1:].split()[0] in wanted
            elif selected:
                residues += len(line.strip())
    return dict(query_residues=residues, engine='REvolutionH-tl', version=VERSION, domain_search='hmmscan-tree-representatives', representative_policy=dict(method='mmseqs-joint-v1', identity=0.90, coverage=0.95, max_tips=2), oma_database=str(db.resolve()),
                oma_release=release or None, oma_sha256=digest(db) if db.is_file() else None)


def case_plan(args, gids, families, rows, state, scratch, dbsize, lock_fds=(), policy=None, core_nids=frozenset()):
    """Run only pending HOGs. Explicitly carry untyped and FLANKING members forward."""
    if policy is not None and (policy['method'] != 'mmseqs-joint-v1' or policy['max_tips'] not in (1, 2, 3)):
        raise ValueError('Unknown representative policy: ' + str(policy))
    pending = {}
    records = {}
    for gid in gids:
        if (state / 'families' / str(gid) / 'outputs.json').is_file():
            continue
        hog, members = families[gid]
        targets = [n for n in members if len(rows[n]) < 10 or rows[n][9] == 'TARGET']
        if core_nids and members and all(n in core_nids for n in members):
            grp = [[n] for n in members] if hog.startswith('__nohog__:') else [list(members)]
            records[gid] = dict(status='step0_core_bypass', groups=grp, tree=None)
            continue
        status = 'no_oma_hog' if hog.startswith('__nohog__:') else 'single_species'
        records[gid] = dict(status=status, groups=[[n] for n in members], tree=None)
        if status != 'no_oma_hog' and len({n.rsplit('@@', 1)[1] for n in targets}) > 1:
            pending[gid] = targets
    if policy:
        for record in records.values():
            record['orthology_groups'] = list(record['groups'])
    if not pending:
        return records
    folder = scratch / 'query-orthology'
    folder.mkdir()
    path = folder / 'input.json'
    if runtime_bootstrap.has_bundled_runtime(PACKAGE):
        _, runtime = runtime_bootstrap.load(PACKAGE)
        mmseqs_bin = str(runtime['mmseqs']) if policy else None
        diamond_bin = str(runtime['diamond'])
        bmg_cmd = [runtime['BUSCO Python'], '-I', '-S', PACKAGE/'lib/query_bmg.py', path]
    else:
        import sys
        from vendor_tools import find_tool
        mmseqs_bin = str(find_tool('mmseqs', root=PACKAGE)) if policy else None
        diamond_bin = str(find_tool('diamond', root=PACKAGE))
        bmg_cmd = [sys.executable, str(PACKAGE/'lib/query_bmg.py'), str(path)]
    path.write_text(json.dumps({'families': pending, 'files': str(state/'prepared/filesdir'),
                                'representative_policy': policy, 'lock_fds': lock_fds, 'mmseqs': mmseqs_bin, 'diamond': diamond_bin, 'dbsize': dbsize, 'threads': args.th * args.pj}))
    env = os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    subprocess.run(bmg_cmd,
                   check=True, env=env, pass_fds=lock_fds)
    for gid, members in pending.items():
        result = json.loads((folder / (str(gid) + '.json')).read_text())
        groups = result['groups']
        if sorted(n for group in groups for n in group) != sorted(members):
            raise ValueError('Incomplete REvolutionH-tl output for family ' + str(gid))
        included = set(members)
        extras = [[n] for n in families[gid][1] if n not in included]
        groups.extend(extras)
        if policy:
            result['orthology_groups'].extend(extras)
        records[gid] = result
    shutil.rmtree(folder)
    return records


def publish(state, data, dest, rows):
    report = dest / 'query_orthology'
    if report.is_symlink() or report.is_file():
        report.unlink(missing_ok=True)
    elif report.is_dir():
        shutil.rmtree(report, ignore_errors=True)
    report.mkdir(parents=True, exist_ok=True)
    (report / 'provenance.json').write_text(json.dumps(data['query_orthology'], indent=2) + '\n')
    with (report / 'members.tsv').open('w') as members, gzip.open(report / 'gene_trees.tsv.gz', 'wt') as trees, gzip.open(report / 'joint_trees.tsv.gz', 'wt') as joint:
        joint.write('OMA_HOG\tsearch_rep\tquery_tips_after_trimming\tprojection_allowed\ttree_newick\n')
        members.write('OMA_HOG\tNID\tprotein_id\tsource\trole\trepresentative\tstatus\tortho_group_first_nid\tgroup_scan_sequence\tdomain_search_method\tplanned_tree_source\ttree_role\ttree_available\n')
        trees.write('OMA_HOG\ttree_NHX\n')
        for gid, (hog, _) in enumerate(data['families']):
            record = json.loads((state/'families'/str(gid)/'query_orthology.json').read_text())
            seen = set(record.get('inferred', []))
            ortho = {n:g[0] for g in record.get('orthology_groups', record['groups']) for n in g}
            base = state/'families'/str(gid)
            units = {n: base/'units'/str(i) for i, unit in enumerate(record.get('orthology_groups', [])) for n in unit}
            if not (base/'units').is_dir():
                units = {}
            for part in record['groups']:
                scope = units.get(part[0], base)
                receipt = scope/'profile_search.json'
                method = json.loads(receipt.read_text())['method'] if receipt.is_file() else 'hmmscan'
                for n in part:
                    r = rows[n]
                    role = r[9] if len(r) > 9 else 'TARGET'
                    status = record['status']
                    if role != 'TARGET':
                        status = 'excluded_flanking'
                    elif status == 'inferred' and n not in seen:
                        status = 'no_cross_species_hit'
                    anchor = record.get('tree_source', {}).get(n, part[0])
                    tree_role = ('excluded_flanking' if role != 'TARGET' else
                                 'selected_query' if anchor == n else 'projected')
                    members.write('\t'.join([r[6], n, r[2], r[3], role, part[0], status,
                                             ortho.get(n, n), ','.join(record.get('domain_queries', {}).get(ortho.get(n,n), [part[0]])),
                                             method, anchor, tree_role,
                                             str((scope/'treedir'/(r[1]+'.treefile')).is_file()).lower()]) + '\n')
                rep = part[0]
                joint_path = scope/'joint_trees'/(rep + '.nwk')
                if joint_path.is_file():
                    from member_artifacts import leaf_spans
                    text = joint_path.read_text().strip()
                    labels = {label for _, _, label in leaf_spans(text)}
                    present = [q for q in record['tree_queries'][rep] if rows[q][1] in labels]
                    tree_ok = (scope/'joint_trees'/(rep+'.status.json')).read_text()
                    joint.write('\t'.join([hog, rep, ','.join(present), str(json.loads(tree_ok)['projection_allowed']).lower(), text]) + '\n')
            if record['tree']:
                trees.write(hog + '\t' + record['tree'] + '\n')

        if data.get('flank_screen_sha256'):
            from flank_swissprot import LEGACY_SCREEN_BACKUP, SCREEN
            legacy_p = dest / LEGACY_SCREEN_BACKUP
            screen_src = legacy_p if legacy_p.is_file() else (dest / SCREEN)
            calls = json.loads(screen_src.read_text()).get('calls') or {}
            deferred = (state/'prepared/flank-neighborhoods.sqlite3').is_file()
            for nid, hit in calls.items():
                if nid not in rows:
                    continue
                is_thin = isinstance(hit, dict) and 'thin' in hit
                is_same = (hit == 'same') or (isinstance(hit, dict) and hit.get('reason') == 'same')
                if deferred or is_same or is_thin:
                    r = rows[nid]
                    members.write('\t'.join([r[6], nid, r[2], r[3], 'FLANKING', nid,
                        'excluded_flanking', nid, '', 'thin' if is_thin else 'Swiss-Prot', '', 'excluded_flanking', 'false'])+'\n')
