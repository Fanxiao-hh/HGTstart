"""Distributed multi-assembly preparation. Assembly and family indices are independent."""
import json
import os
import shutil
import shlex
import sys
from pathlib import Path

import caller_steps as cs
import family_flow as flow


def stamp(path):
    path = Path(path).resolve(strict=True)
    stat = path.stat()
    return [str(path), stat.st_size, stat.st_mtime_ns]


def normalize(args, mode):
    """Normalize once per distributed workdir before parsing the assembly lists."""
    root = Path(args.workdir or mode + '_work').absolute()
    state = root / '.hgtstart6'
    folder = state / 'assemblies'
    cache = folder / 'normalized.json'
    if not getattr(args, 'step0_part', None) and not cache.is_file():
        cs.ensure_standard(args)
        return
    root.mkdir(parents=True, exist_ok=True)
    if not state.exists() and any(p.name not in ('logs', '.hgtstart6') for p in root.iterdir()):
        raise ValueError('Choose a fresh workdir for distributed Step 0')
    fields = ('fl', 'gff3', 'gtf', 'gff')
    original = {k: getattr(args, k, None) for k in fields}
    files = [stamp(p) for names in [*original.values(), getattr(args, 'gnm', None)]
             if names for p in names.split(',') if p]
    target = getattr(args, 'target', None)
    if target and os.path.isfile(target):
        files.append(stamp(target))
    with flow.locked(state / 'prepare.lock'):
        if cache.exists():
            entry = flow.load(cache)
            if entry['original'] != original or entry['inputs'] != files:
                raise ValueError('Input files changed after distributed Step 0 preparation')
            for identity in entry['generated']:
                if stamp(identity[0]) != identity:
                    raise ValueError('Normalized input changed: ' + identity[0])
            for k, v in entry['values'].items():
                setattr(args, k, v)
            return
        if (state / 'prepared').exists() or (root / 'case_commands/manifest.json').exists():
            raise ValueError('Existing serial preparation detected. Use a separate workdir.')
        generated = cs.ensure_standard(args)
        values = {k: getattr(args, k, None) for k in fields}
        flow.atomic(cache, json.dumps(dict(original=original, inputs=files, values=values,
                                          generated=[stamp(p) for p in generated])))


def write_commands(args, mode, folder, count):
    cmd = [str(Path(cs.BASE_DIR) / 'hgtstart'), '-mode', mode,
           *flow.selectors(sys.argv[1:]), '--workdir', args.workdir,
           '--case', str(args.case), '--step', '0', '--step0-part']
    prefix = 'cd ' + shlex.quote(os.getcwd()) + ' && ' + shlex.join(cmd) + ' '
    dest = folder.parent.parent / 'case_commands'
    for name, indices in [('inputs', ['inputs']), ('assemblies', range(1, count + 1)),
                          ('merge', ['merge'])]:
        flow.atomic(dest / ('step0.' + name + '.sh'),
                    ''.join(prefix + str(index) + '\n' for index in indices))
    print('Step 0 command lists in %s (%d assemblies)' % (dest, count))


def plan_for(args, mode, state, manifest):
    folder = state / 'assemblies'
    path = folder / 'plan.json'
    oma = Path(args.omamer_db or Path(args.db) / 'routinedatabase/oma/omamerdb.h5')
    use_oma = args.clust != 'mmseqs' and oma.is_file()
    target = getattr(args, 'target', None)
    from protein_quality import POLICY
    key = dict(flank_locus_policy=cs.FLANK_LOCUS_POLICY, query_quality_policy=POLICY, target_file=stamp(target) if target and os.path.isfile(target) else None, config=flow.config(args, mode), requested=args.case, slots=args.max_active_cases,
               node_scratch=args.node_scratch, proteomes=[stamp(f) for f in args.fls],
               oma=stamp(oma) if use_oma else None)
    with flow.locked(state / 'prepare.lock'):
        if path.exists():
            plan = flow.load(path)
            cmp_key = dict(key)
            if 'config' in plan.get('key', {}):
                cmp_key['config'] = flow.normalize_legacy_config(key['config'], plan['key']['config'])
                if flow.is_prefilter_only_retune(cmp_key['config'], plan['key']['config']):
                    plan['key']['config'] = key['config']
                    flow.atomic(path, json.dumps(plan))
                    return plan
            if cmp_key != plan['key']:
                raise ValueError('Inputs or parameters differ from the distributed Step 0 plan')
            return plan
        if manifest.exists() or (state / 'prepared').exists():
            raise ValueError('Existing serial preparation detected. Use a separate workdir.')
        if len(set(cs.species_stems(args))) != len(args.fls):
            raise ValueError('Assembly proteome filenames must have unique output stems')
        folder.mkdir(exist_ok=True)
        pool, _, _ = cs.select_multi_queries(args)
        batches = [[] for _ in args.fls]
        with (folder / 'all.faa').open('w') as merged:
            for ordinal, (_, seq, owner) in enumerate(pool):
                record = '>n__%d@@%s\n%s\n' % (ordinal, args.ids[owner], seq)
                batches[owner].append(record)
                merged.write(record)
        tax = cs.load_lineage_index(args.db)
        items = []
        for index, records in enumerate(batches):
            stage = folder / str(index + 1) / 'output'
            stage.mkdir(parents=True, exist_ok=True)
            with (stage / 'queries.faa').open('w') as source:
                source.writelines(records)
            lineage = cs.resolve_lineage(args.ids[index], args.db, tax=tax)
            items.append(dict(count=len(records), lineage=lineage))
        plan = dict(key=key, assemblies=items)
        flow.atomic(path, json.dumps(plan))
        return plan


def inputs(args, split, state, folder):
    # Independent of OMAmer/BUSCO. Only this writer creates the global protein files.
    marker = folder / 'inputs.done'
    with flow.locked(folder / 'inputs.lock'):
        if flow.done(marker):
            return
        prep = state / 'prepared'
        flow.remove(prep)
        prep.mkdir()
        split(flow.scoped(args, prep))
        flow.atomic(marker, 'DONE\n')


def assembly(args, folder, plan, index):
    item = plan['assemblies'][index]
    work = folder / str(index + 1)
    marker = work / 'done'
    with flow.locked(work / 'assembly.lock'):
        if flow.done(marker):
            return
        stage = work / 'output'
        stage.mkdir(exist_ok=True)
        a = flow.scoped(args, stage)
        a.fls, a.ids = [args.fls[index]], [args.ids[index]]
        source = stage / 'queries.faa'
        if item['count'] and plan['key']['oma'] and not flow.done(work / 'oma.done'):
            with source.open() as fasta:
                nids = {line[1:].strip() for line in fasta if line.startswith('>')}
            if len(nids) != item['count']:
                raise ValueError('Query FASTA differs from the assembly plan')
            hog = stage / 'hog.tsv'
            cs.run([cs.block('annotate'), '-i', str(source), '-d', plan['key']['oma'][0],
                    '-o', str(hog), '-t', str(args.th * args.pj)])
            validate_hogs(hog, nids)
            flow.atomic(work / 'oma.done', 'DONE\n')
        cs.step0_coregene(a, lineages=[item['lineage']])
        if not (stage / 'coregene/core_ids.txt').is_file():
            raise ValueError('Missing BUSCO output for assembly %d' % (index + 1))
        flow.atomic(marker, 'DONE\n')


def validate_hogs(path, expected):
    seen = set()
    with path.open() as src:
        if len(src.readline().rstrip().split('\t')) < 2:
            raise ValueError('Invalid OMAmer header: ' + str(path))
        for line in src:
            fields = line.rstrip('\n').split('\t')
            nid = fields[0]
            if len(fields) < 2 or nid not in expected or nid in seen:
                raise ValueError('Invalid or duplicate OMAmer query: ' + nid)
            seen.add(nid)
    if seen != expected:
        raise ValueError('Missing OMAmer rows (including unassigned queries): ' + str(path))


def merge(args, mode, state, manifest, plan):
    folder = state / 'assemblies'
    prep = state / 'prepared'
    missing = [str(i) for i in range(1, len(args.fls) + 1) if not flow.done(folder / str(i) / 'done')]
    if not flow.done(folder / 'inputs.done') or missing:
        raise ValueError('Incomplete distributed Step 0; inputs and every assembly must finish. Missing assemblies: ' + ','.join(missing))
    if manifest.exists():
        data = flow.reconcile_prefilter_retune(args, mode, state.parent, state, manifest, flow.load(manifest))
        flow.check_config(args, mode, data)
        flow.atomic(flow.receipt(state.parent, 0), 'DONE\n')
        return
    a = flow.scoped(args, prep)
    rows = cs.read_qid(a.qid_file)
    if len(rows) != sum(item['count'] for item in plan['assemblies']):
        raise ValueError('Shared query count differs from assembly plan')
    multi = len(args.fls) > 1
    stems = cs.species_stems(args) if multi else []
    has_oma = bool(plan['key']['oma'])
    merged_fasta = prep / 'filesdir/all.faa'
    if not merged_fasta.exists():
        flow.link_or_copy(folder / 'all.faa', merged_fasta)
    header = None
    hits = {}
    for i, item in enumerate(plan['assemblies']):
        stage = folder / str(i + 1) / 'output'
        if has_oma and item['count']:
            with (stage / 'hog.tsv').open() as src:
                line = src.readline()
                if header is None:
                    header = line
                if line != header:
                    raise ValueError('Inconsistent OMAmer output columns')
                for hit in src:
                    nid = hit.split('\t', 1)[0]
                    if nid in hits:
                        raise ValueError('Duplicate assembled OMAmer query: ' + nid)
                    hits[nid] = hit
        detail = prep / 'coregene'
        if multi:
            detail = detail / ('species_%02d' % i)
        detail.parent.mkdir(exist_ok=True)
        if not detail.exists():
            detail.symlink_to(os.path.relpath(stage / 'coregene', detail.parent), target_is_directory=True)
        if (stage / 'COREids.txt').exists():
            dest = prep / (stems[i] + '_dir') if multi else prep
            dest.mkdir(exist_ok=True)
            shutil.copy2(stage / 'COREids.txt', dest / 'COREids.txt')
    if has_oma:
        if set(hits) != {row[0] for row in rows}:
            raise ValueError('Merged OMAmer identities differ from shared query IDs')
        with (prep / 'hog.tsv').open('w') as hog:
            hog.write(header)
            for row in rows:
                line = hits[row[0]]
                row[6] = line.rstrip('\n').split('\t', 2)[1]
                hog.write(line)
    a.target_resolved = rows[0][0]
    a.hid_species = cs.qid_rows_hid_species(rows, fls=args.fls)
    tmp = prep / 'Query_sequences_id.merge'
    cs.write_qid(tmp, rows)
    os.replace(tmp, a.qid_file)
    flow.finish_prepare(args, mode, state, manifest, prep, a)
    flow.atomic(flow.receipt(state.parent, 0), 'DONE\n')


def run(args, mode, split, state, manifest):
    part = args.step0_part
    if args.step != '0' or mode not in ('multiseqs', 'multigenomes'):
        raise ValueError('--step0-part requires multigenomes or multiseqs --step 0')
    if part not in ('plan', 'inputs', 'merge') and not (part.isascii() and part.isdigit() and 1 <= int(part) <= len(args.fls)):
        raise ValueError('--step0-part must be plan, inputs, merge or an assembly index 1..%d' % len(args.fls))
    plan = plan_for(args, mode, state, manifest)
    folder = state / 'assemblies'
    if part == 'plan':
        with flow.locked(folder / 'commands.lock'):
            write_commands(args, mode, folder, len(args.fls))
    elif part == 'inputs':
        inputs(args, split, state, folder)
    elif part == 'merge':
        with flow.locked(state / 'prepare.lock'):
            merge(args, mode, state, manifest, plan)
            if args.savestoragespace:
                (folder / 'all.faa').unlink(missing_ok=True)
                for i in range(1, len(args.fls) + 1):
                    for name in ('queries.faa', 'hog.tsv'):
                        (folder / str(i) / 'output' / name).unlink(missing_ok=True)
    else:
        assembly(args, folder, plan, int(part) - 1)
