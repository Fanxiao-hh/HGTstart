#!/usr/bin/env python3
"""Export matched Step 1 timings to JSON Lines. No scheduler calls."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import case_balance as cb


def records(work, run, accounting=None, exclude=()):
    data = json.loads((work/'case_commands/manifest.json').read_text())
    conf = data['config']
    key = cb.profile(conf['mode'], conf['parameters'])
    if accounting is not None:
        features, missing = cb.measure(data['families'], work/'.hgtstart6/prepared')
        if missing:
            raise ValueError('Missing lengths for %d queries in %s' % (missing, run))
    for case, ids in enumerate(data['cases'], 1):
        if (work/'case_commands/assisted'/('%d.json' % case)).is_file():
            continue
        if accounting is not None and (work/'case_commands/lent'/('%d.json' % case)).is_file():
            continue
        receipt = work/'.progress/step1'/('case%d' % case)
        if case in exclude or not receipt.is_file() or receipt.read_text().strip() != 'DONE':
            continue
        if accounting is not None:
            if case not in accounting:
                continue
            duration, cpus = accounting[case]
            if 'case_schedule' in data and data['case_schedule']['predictions'][case-1]['workers'] > 1:
                continue
            row = dict(schema=cb.SCHEMA, case=case, profile=key, features=cb.total(features, ids),
                       seconds=duration, cpus=cpus)
        else:
            p = work/'case_commands/timings'/('case%d.json' % case)
            if not p.is_file():
                continue
            row = json.loads(p.read_text())
            if row['profile'] != key or row['case'] != case or row['features'] != data['case_schedule']['predictions'][case-1]['features']:
                raise ValueError('Stale timing record: %s' % p)
        yield dict(row, run=run)


def accounting_rows(path, job):
    rows = {}
    seen = set()
    for line in path.read_text().splitlines():
        task, state, code, seconds, cpus = line.rstrip('|').split('|')
        if not task.startswith(job + '_'):
            continue
        case = int(task.split('_')[1])
        if case in seen:
            rows.pop(case, None)
        elif state == 'COMPLETED' and code == '0:0' and int(seconds) > 0 and int(cpus) > 0:
            rows[case] = (int(seconds), int(cpus))
        seen.add(case)
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work', type=Path)
    parser.add_argument('--run', required=True, help='unique run label')
    parser.add_argument('--accounting', type=Path, help='sacct -XnP --format=JobID,State,ExitCode,ElapsedRaw,AllocCPUS')
    parser.add_argument('--job', help='array job ID for the accounting file')
    parser.add_argument('--exclude', type=int, nargs='*', default=[])
    a = parser.parse_args()
    if bool(a.accounting) != bool(a.job):
        parser.error('--accounting and --job must be specified together')
    rows = accounting_rows(a.accounting, a.job) if a.accounting else None
    for item in records(a.work, a.run, rows, a.exclude):
        print(json.dumps(item))
