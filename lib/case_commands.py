"""Prepare multiseqs once, then emit explicit case commands without submitting."""
import hashlib
import json
import os
from pathlib import Path
import shlex
import sys
import time

import case_pipeline as cp


def stages(value):
    # In case-preparation mode, step0 is the entry for the 0 / 1 / 2 / 3 command
    # lists (step2/step3 separate, 2026-11-15; the old merged '23' is no longer emitted).
    return ['0', '1', '2', '3'] if cp.selected_steps(value) == [0] else cp.phases(value)


def is_generator(args):
    return args.case > 0 and args.case_id == 0


def validate(args):
    if args.case < 0 or args.case_id < 0 or args.case_id > args.case:
        raise ValueError('require 0 <= case-id <= case')
    if args.th < 1 or args.pj < 1:
        raise ValueError('-th and -pj must be positive')
    cp.selected_steps(args.step)


def check_preparation_destination(args):
    root = Path(args.workdir)
    if (root/'case_commands/manifest.json').exists():
        raise RuntimeError('Case commands already prepared. Reuse case_commands/step*.commands.sh; '
                           'do not rerun global preparation over existing evidence.')
    for path in (root/'.case_pipeline').glob('*/state.json'):
        if cp.load(path).get('status') != 'DONE':
            raise RuntimeError('Existing unfinished controller plan: %s; use an independent workdir.' % path)
    for path in (root/'.progress').glob('step*/case*'):
        raise RuntimeError('Existing case output: %s; do not overwrite an existing run.' % path)


def check_runtime(root):
    busco = Path(root)/'tools/busco.sh'
    if not busco.is_file() or not os.access(str(busco), os.X_OK):
        raise RuntimeError('BUSCO executable is missing or not executable: %s' % busco)


def verify_prepared(args):
    root = Path(args.workdir)
    required = ['Query_sequences_id.txt', 'filesdir/all.faa']
    if args.clust.lower() != 'mmseqs':
        required.append('hog.tsv')
    # COREids.txt: single-species runs write it at the workdir root; multi-species
    # runs write one per <fl_stem>_dir (step0_coregene never merges across species).
    fls = getattr(args, 'fls', None) or []
    fallback_cores = {}
    if len(fls) > 1:
        from caller_steps import resolve_fl_stems
        stems = resolve_fl_stems(fls)
        for si, s in enumerate(stems):
            rel_c = os.path.join('%s_dir' % s, 'COREids.txt')
            required.append(rel_c)
            fallback_cores[rel_c] = root / 'coregene' / ('species_%02d' % si) / 'core_ids.txt'
    else:
        required.append('COREids.txt')
    records = {}
    for name in required:
        path = root/name
        if (not path.is_file() or path.stat().st_size == 0) and name in fallback_cores:
            fb = fallback_cores[name]
            if fb.is_file() and fb.stat().st_size > 0:
                path.parent.mkdir(parents=True, exist_ok=True)
                import shutil
                shutil.copy2(fb, path)
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError('Step0 preparation incomplete: %s; no case commands emitted.' % path)
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for block in iter(lambda: stream.read(1048576), b''):
                digest.update(block)
        records[name] = {'bytes': path.stat().st_size, 'sha256': digest.hexdigest()}
    return records


def command_groups(args, mode, argv, root):
    # Remove only execution selectors. Preserve biological parameters and quoting.
    base = []; i = 0
    while i < len(argv):
        value = argv[i]; key = value.split('=', 1)[0].lstrip('-')
        if value.startswith('-') and key in ('mode', 'step', 'case', 'case-id', 'workdir'):
            i += 1 if '=' in value else 2
            continue
        base.append(value); i += 1
    prefix = [sys.executable, str(Path(root)/'hgtstart'), '-mode', mode] + base
    groups = []
    for stage in stages(args.step):
        sharded = stage in ('0', '1', '2', '3', '23')
        commands = []
        for cid in range(1, (args.case if sharded else 1) + 1):
            command = prefix + ['--workdir', os.path.abspath(args.workdir), '--step', stage,
                                '--case', str(args.case if sharded else 0)]
            if sharded:
                command += ['--case-id', str(cid)]
            commands.append(command)
        groups.append({'step': stage, 'commands': commands, 'sharded': sharded})
    return groups


def backup_preparation(root):
    """--force-prepare: 把旧 case_commands 移到 .bak_<时间> 目录, 允许重新准备。"""
    import shutil as _shutil
    folder = Path(root) / 'case_commands'
    if not folder.exists():
        return None
    backup = Path(root) / ('case_commands.bak_%s' % time.strftime('%Y%m%d_%H%M%S'))
    _shutil.move(str(folder), str(backup))
    print('[case commands] previous preparation backed up to %s' % backup, file=sys.stderr)
    return backup


def publish(args, mode, argv, root, prepared=None, output=None, merge=False):
    groups = command_groups(args, mode, argv, root)
    folder = Path(args.workdir)/'case_commands'; folder.mkdir(exist_ok=True)
    output = sys.stdout if output is None else output
    manifests = []
    for group in groups:
        lines = [' '.join(map(shlex.quote, command)) for command in group['commands']]
        name = 'step%s.commands.sh' % group['step']
        # These are commands for the user's scheduler, not bsub instructions.
        text = '#!/bin/sh\n# Complete the previous stage before running this stage.\nset -e\n' + '\n'.join(lines) + '\n'
        path = folder/name
        if path.exists() and path.read_text() != text:
            if not merge:
                raise RuntimeError('Refusing to overwrite a different command list: %s' % path)
            # merge (--add-missing-steps): 已有文件原样保留, 仅登记不进名单.
            manifests.append({'step': group['step'], 'count': len(lines),
                              'sharded': group['sharded'],
                              'path': str(path),
                              'sha256': hashlib.sha256(path.read_text().encode()).hexdigest(),
                              '_text': None, '_lines': None})
            continue
        manifests.append({'step': group['step'], 'count': len(lines), 'sharded': group['sharded'],
                          'path': str(path), 'sha256': hashlib.sha256(text.encode()).hexdigest(),
                          '_text': text, '_lines': lines})
    manifest = {'version': 1, 'case_n': args.case, 'th': args.th, 'pj': args.pj,
                'mode': mode, 'requested_step': args.step, 'workdir': os.path.abspath(args.workdir),
                'global_preparation': prepared, 'submitted_jobs': 0,
                'stages': [{k: v for k, v in m.items() if not k.startswith('_')} for m in manifests]}
    existing = folder/'manifest.json'
    if existing.exists():
        old = cp.load(existing)
        if not merge and old != manifest:
            raise RuntimeError('Refusing to overwrite an existing preparation manifest: %s' % existing)
        if merge:
            # 增量补生成: 保留旧 stage (按 step 去重, 新生成的优先), 补齐 manifest.
            by_step = {str(s['step']): s for s in old.get('stages', [])}
            for stage in manifest['stages']:
                by_step[str(stage['step'])] = stage
            manifest['stages'] = [by_step[k] for k in sorted(by_step)]
    for entry in manifests:
        if entry.get('_text') is None:
            continue
        path = Path(entry['path'])
        if not path.exists():
            with path.open('x') as stream: stream.write(entry['_text'])
    if not existing.exists() or merge:
        cp.save(existing, manifest)
    print('# Step0 global preparation completed.' if prepared is not None else '# Case commands; no computation or submission by this generator.', file=output)
    print('# Run each stage through your scheduler; wait for all cases before the next stage.', file=output)
    for entry in manifests:
        print('# STEP %s: %d commands; %s' % (entry['step'], entry['count'], entry['path']), file=output)
        if entry.get('_lines'):
            for line in entry['_lines']: print(line, file=output)
    print('[case commands] Saved %d commands in %s; submitted no jobs.' %
          (sum(m['count'] for m in manifests if m.get('_lines') is not None), folder), file=sys.stderr)


def require_previous(args, previous):
    """Check the declared case count, including cases that have not started yet."""
    path = Path(args.workdir)/'case_commands/manifest.json'
    if not path.exists(): return
    manifest = cp.load(path)
    for group in manifest['stages']:
        if str(previous) not in group['step'] or not group['sharded']: continue
        missing = []
        for cid in range(1, manifest['case_n'] + 1):
            marker = Path(args.workdir)/'.progress'/('step'+str(previous))/('case%d' % cid)
            if not marker.is_file() or marker.read_text().splitlines()[:1] != ['DONE']:
                missing.append(cid)
        if missing:
            # 缺案例清单 (用户点名 2026-11-17): 全量未 DONE case + 逐条重跑命令,
            # stdout 编号清单 + 落盘 .progress/stepN/missing_commands.sh。
            import caller_steps as cs
            path = cs.write_missing_commands(args.workdir, previous, missing, args=args)
            raise RuntimeError('Step%d is incomplete: %d/%d case(s) not DONE '
                               '(full list + rerun commands: %s). '
                               'No waiting job or automatic submission was started.'
                               % (previous, len(missing), manifest['case_n'], path))


def check_step(workdir, step):
    """统一的"某步完成判定"接口 (接管作业题 #1): 外部工具不必自己数文件。

    委托 caller_steps.step_complete_summary: 分片 step(0-3) total 取 manifest
    case_n (回退 .progress 实际 case 数), done 数 case* 且内容含 DONE (忽略
    *.policy.json 等附属); 非分片 step(4/5) 看 'all'。返回 (done, total, missing)。
    """
    import caller_steps as cs
    return cs.step_complete_summary(workdir, int(step))


def wait_previous(args, previous, seconds):
    """接管作业题 #2: 可选的前一步等待 (默认关闭, 行为与过去完全一致)。

    --wait-previous N: 最多等 N 秒, 每 30 秒重试一次 require_previous;
    到期仍不齐才抛错 (即旧行为)。
    """
    deadline = time.time() + max(0, int(seconds or 0))
    while True:
        try:
            require_previous(args, previous)
            return
        except RuntimeError:
            if time.time() + 30 >= deadline:
                raise
            print('[wait-previous] step%d incomplete; retrying in 30s '
                  '(deadline in %.0fs)' % (previous, deadline - time.time()),
                  file=sys.stderr)
            time.sleep(30)


def check_step_cli(argv):
    """`hgtstart --check-step N --workdir W [--write]`: 输出 done/total 与缺失 id
    (exit 0=齐, 1=缺)。--write: 完成时补写 STEP_COMPLETE.json (旧版 hgtstart
    跑出的目录没有该标记, 事后补写同样只读收据、不触碰任何 case 收据)。"""
    workdir = None
    step = None
    write = False
    i = 0
    while i < len(argv):
        key, equal, value = argv[i].lstrip('-').partition('=')
        if argv[i].startswith('-') and key in ('check-step', 'workdir'):
            if not equal:
                i += 1
                value = argv[i] if i < len(argv) else ''
            if key == 'check-step':
                step = value
            else:
                workdir = value
        elif argv[i] in ('--write', '-write'):
            write = True
        i += 1
    if not step or not workdir:
        print('[ERR] usage: hgtstart --check-step <0-5> --workdir <dir>', file=sys.stderr)
        return 2
    try:
        done, total, missing = check_step(workdir, step)
    except (OSError, ValueError) as exc:
        print('[ERR] check-step failed: %s' % exc, file=sys.stderr)
        return 2
    print('step%s: %d/%d DONE%s' % (step, done, total,
                                     '' if not missing else '; missing: %s'
                                     % ','.join(map(str, missing[:20]))
                                     + (' (+%d more)' % (len(missing) - 20) if len(missing) > 20 else '')))
    if done >= total:
        summary = os.path.join(workdir, '.progress', 'step%s' % step, 'STEP_COMPLETE.json')
        if os.path.isfile(summary):
            print('step%s: complete (summary: %s)' % (step, summary))
        elif write:
            import caller_steps as cs
            path = cs.write_step_complete_summary(workdir, int(step))
            print('step%s: complete (summary written: %s)' % (step, path))
    return 0 if done >= total else 1
