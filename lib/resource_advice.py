#!/usr/bin/env python3
"""Compare thread/job layouts before starting HGTstart7."""
import argparse
from worker_policy import budget, plans


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cpus', type=int, help='CPUs allocated per worker')
    p.add_argument('--jobs', type=int, help='upper bound on independent jobs per worker')
    p.add_argument('--tree', default='FastTree')
    p.add_argument('--memory-gib', type=float)
    p.add_argument('--job-gib', type=float)
    p.add_argument('--advisor', metavar='THIN_OR_GGUF', help='optional local Qwen3-0.6B CPU planner')
    p.add_argument('--goal', help='short resource preference for the optional local planner')
    a = p.parse_args(argv)
    if a.goal and not a.advisor:
        p.error('--goal requires --advisor THIN_OR_GGUF')
    try:
        n = budget(a.cpus)
        choices = plans(n, a.jobs, a.memory_gib, a.job_gib, a.tree)
    except (ValueError, OverflowError) as exc:
        p.error(str(exc))
    print('Worker budget: %d CPUs. Heuristics only. Check memory and scheduler limits.' % n)
    if a.advisor:
        from local_advisor import recommend, DESCRIPTION
        row, label, source = recommend(a.advisor, a.goal or 'balanced', n, choices)
        print('Suggestion [%s, %s]: -th %s -pj %s' % (source, label, row['th'], row['pj']))
        print(DESCRIPTION[label])
    for r in choices:
        print('{strategy:12} -th {th} -pj {pj}   ({cpus} CPUs)'.format(**r))


if __name__ == '__main__':
    main()
