#!/usr/bin/env python3
"""队列级进度总览 (2026-11-17): 一眼看清"哪个任务哪一步全部 case 跑完了"。

用法:
    python3 tools/step_progress.py <路径1> [路径2 ...] [--write-complete]
每个参数若是 workdir (含 .progress/ 或 case_commands/manifest.json) 直接统计;
若是目录则递归(≤3 层)查找其下的 workdir。统计依据与 hgtstart 内部完全一致
(step_complete_summary: case* 收据内容含 DONE; step4/5 看 all), 完成列带 ✓。

--write-complete: 对已完成的步但尚无 STEP_COMPLETE.json 的目录, 依据现有收据
补写标记 (旧版 hgtstart 跑出的目录没有该标记; 补写只读收据, 不触碰 case 收据)。

输出: 每个 workdir 一行, 列 step0..5 显示 done/total(✓/!)。退出码: 0=全部完成, 1=存在未完成。
"""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'lib'))
import caller_steps as cs


def find_workdirs(root, depth=0):
    if depth > 3:
        return []
    if os.path.isdir(os.path.join(root, '.progress')) \
            or os.path.isfile(os.path.join(root, 'case_commands', 'manifest.json')):
        return [root]
    out = []
    try:
        for name in sorted(os.listdir(root)):
            p = os.path.join(root, name)
            if os.path.isdir(p) and not os.path.islink(p):
                out += find_workdirs(p, depth + 1)
    except OSError:
        pass
    return out


def main():
    write_complete = '--write-complete' in sys.argv
    targets = [a for a in (sys.argv[1:] or ['.']) if a != '--write-complete']
    workdirs = []
    for t in targets:
        workdirs += find_workdirs(t)
    workdirs = sorted(set(workdirs))
    if not workdirs:
        print('no workdir found under: %s' % ' '.join(targets))
        return 2
    all_complete = True
    backfilled = []
    print('%-46s %s' % ('workdir', ' '.join('step%d     ' % s for s in range(6))))
    for wd in workdirs:
        cells = []
        wd_complete = True
        for step in range(6):
            try:
                done, total, missing = cs.step_complete_summary(wd, step)
            except (OSError, ValueError):
                done, total, missing = 0, 0, []
            if not total:
                cells.append('   -    ')
                continue
            complete = done >= total
            cells.append('%3d/%-3d%s ' % (done, total, '✓' if complete else '!'))
            if not complete:
                all_complete = False
                wd_complete = False
            elif write_complete and not os.path.isfile(
                    os.path.join(wd, '.progress', 'step%d' % step, 'STEP_COMPLETE.json')):
                backfilled.append((wd, step))
        print('%-46s %s%s' % (wd, ''.join(cells), '  <-- ALL DONE' if wd_complete else ''))
    if write_complete and backfilled:
        for wd, step in backfilled:
            try:
                cs.write_step_complete_summary(wd, step)
            except OSError as exc:
                print('[WARN] backfill %s step%d failed: %s' % (wd, step, exc),
                      file=sys.stderr)
        print('backfilled STEP_COMPLETE.json: %d' % len(backfilled))
    return 0 if all_complete else 1


if __name__ == '__main__':
    sys.exit(main())
