#!/usr/bin/env python3
"""Summarize steps 0 through 5 for each work directory, searching up to three levels below a supplied directory. With --write-complete, backfill missing completion markers without changing case receipts. Exit with status 1 if any step is incomplete."""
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
