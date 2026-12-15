"""Cost-aware Step 1 scheduling. Model input and output contain no sequences."""
import heapq
import json
import math
import statistics
from pathlib import Path

SCHEMA = 1
PRIOR = (0.35, 0.32, 0.38, 0.12, 0.08)
EFFICIENCY = 0.65  # scenario assumption, not a measured parallel speedup


def profile(mode, params):
    return [mode] + [str(params.get(k) or '').lower()
                     for k in ('tbt', 'sst', 'clust', 'prefilter', 'preset')]


def measure(groups, prep):
    """One sequential pass over the exact prepared query FASTA."""
    source = Path(prep) / 'filesdir/all.faa'
    lengths = {}
    if source.is_file():
        name = None
        with source.open() as f:
            for line in f:
                if line.startswith('>'):
                    name = line[1:].split()[0]
                    if name in lengths:
                        raise ValueError('Duplicate FASTA identifier: ' + name)
                    lengths[name] = 0
                elif name is not None:
                    lengths[name] += len(line.strip())
    default = statistics.median(lengths.values()) if lengths else 400
    missing = 0
    result = []
    for _, members in groups:
        aa = squares = 0
        for nid in members:
            length = lengths.get(nid)
            if not length:
                missing += 1
                length = default
            aa += length
            squares += (length / 400.0) ** 2
        n = len(members)
        result.append((1, n, aa / 400.0, squares, n * math.log2(1 + n)))
    return result, missing


def total(features, ids):
    return [sum(col) for col in zip(*(features[i] for i in ids))]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def fit(rows, cpus):
    """Positive ridge fit on relative errors, with robust per-run scaling."""
    if not rows:
        return PRIOR, None
    runs = {}
    for r in rows:
        x, y = r['features'], float(r['seconds'])
        cpu = int(r['cpus'])
        if (len(x) != len(PRIOR) or not all(math.isfinite(v) and v >= 0 for v in x)
                or min(x[:2]) <= 0 or not (math.isfinite(y) and y > 0 and cpu > 0)):
            raise ValueError('Invalid case history')
        runs.setdefault(r['run'], []).append((x, y * cpu / cpus))
    scaled = []
    for samples in runs.values():
        rate = statistics.median(y / dot(x, PRIOR) for x, y in samples)
        for x, y in samples:
            center = dot(x, PRIOR) * rate
            target = max(center / 4, min(y, center * 4))
            scaled.append([v * rate / target for v in x])
    weights = list(PRIOR)
    penalty = max(1, len(scaled) * 0.03)
    for _ in range(32):
        for j, prior in enumerate(PRIOR):
            num = penalty * prior
            den = penalty
            for x in scaled:
                num += x[j] * (1 - dot(x, weights) + x[j] * weights[j])
                den += x[j] * x[j]
            weights[j] = max(0.05 * prior, num / den)
    scale = statistics.median(statistics.median(y / dot(x, weights) for x, y in samples)
                              for samples in runs.values())
    return weights, scale


def allocate(costs, sizes, requested, cooperative):
    """Reserve worker slots for expensive families and LPT-pack the remainder."""
    budget = requested or 1
    if not costs or budget < 1:
        raise ValueError('A non-empty family list and a positive budget are required')
    order = sorted(range(len(costs)), key=lambda i: (-costs[i], i))
    teams = {}
    if cooperative and budget > 1:
        # One primary owns each checkpoint. Extra workers claim pre-existing
        # independent units under the same family, never separate copies.
        limit = [min(64, max(1, n // 12)) for n in sizes]
        pool = [(-costs[i], i, 1) for i in order if limit[i] > 1]
        heapq.heapify(pool)
        remaining = sum(costs)
        slots = budget
        while pool and slots > len(teams) + (len(teams) < len(costs)):
            neg, i, team = heapq.heappop(pool)
            rest_slots = slots - len(teams)
            if -neg <= 1.2 * remaining / max(1, rest_slots):
                break
            if team == 1:
                if slots - 1 < len(teams) + 1 + (len(teams) + 1 < len(costs)):
                    continue
                remaining -= costs[i]
            slots -= 1
            teams[i] = team + 1
            if team + 1 < limit[i]:
                heapq.heappush(pool, (-costs[i] / (1 + EFFICIENCY * team), i, team + 1))
    count = min(len(costs), budget - sum(n - 1 for n in teams.values()))
    cases = [[i] for i in sorted(teams)]
    team_sizes = [teams[i] for i in sorted(teams)]
    loads = [(0.0, j) for j in range(len(cases), count)]
    cases.extend([] for _ in loads)
    team_sizes.extend(1 for _ in loads)
    for i in order:
        if i not in teams:
            load, j = heapq.heappop(loads)
            cases[j].append(i)
            heapq.heappush(loads, (load + costs[i], j))
    if not all(cases) or sorted(i for case in cases for i in case) != list(range(len(costs))):
        raise RuntimeError('Invalid family partition')
    return cases, team_sizes


def plan(groups, requested, features, unknown, key, rows, cpus, cooperative):
    if cpus < 1:
        raise ValueError('Worker CPUs must be positive')
    rows = [r for r in rows if r['profile'] == key and r.get('schema') == SCHEMA]
    coef, scale = fit(rows, cpus)
    costs = [dot(x, coef) for x in features]
    cases, teams = allocate(costs, [len(ids) for _, ids in groups], requested, cooperative)
    workers = list(range(1, len(cases) + 1))
    records = []
    for cid, (case, k) in enumerate(zip(cases, teams), 1):
        workers.extend([cid] * (k - 1))
        x = total(features, case)
        raw = dot(x, coef)
        relative = raw / (1 + EFFICIENCY * (k - 1))
        records.append(dict(case=cid, workers=k, features=x, cost=round(relative, 5),
                            serial_seconds=round(raw * scale, 2) if scale else None,
                            projected_seconds=round(relative * scale, 2) if scale else None))
    return cases, dict(schema=SCHEMA, profile=key, history_cases=len(rows),
                       history_runs=len({r['run'] for r in rows}), missing_lengths=unknown,
                       cpus=cpus, coefficients=list(coef), scale=scale, helper_efficiency=EFFICIENCY,
                       workers=workers, predictions=records)


def prepare(groups, args, mode, prep, supports_units):
    rows = []
    filename = getattr(args, 'case_history', None)
    if filename:
        with open(filename) as f:
            rows = [json.loads(line) for line in f if line.strip()]
    features, unknown = measure(groups, prep)
    cpus = getattr(args, 'case_cpus', None)
    if cpus is None:
        cpus = max(1, (getattr(args, 'th', 1) or 1) * (getattr(args, 'pj', 1) or 1))
    cooperative = supports_units and getattr(args, 'balance_workers', False)
    return plan(groups, args.case, features, unknown, profile(mode, vars(args)), rows, cpus, cooperative)


def table(model):
    lines = ['case\tworkers\tfamilies\tsequences\tresidues\tcost\tserial_seconds\tprojected_seconds']
    for rec in model['predictions']:
        nf, n, aa = rec['features'][:3]
        lines.append('\t'.join(map(str, (rec['case'], rec['workers'], nf, n, round(aa * 400),
                                         rec['cost'], rec['serial_seconds'] if rec['serial_seconds'] is not None else 'NA',
                                         rec['projected_seconds'] if rec['projected_seconds'] is not None else 'NA'))))
    return '\n'.join(lines) + '\n'


def sample(data, cid, seconds, cpus):
    """Only unassisted, fresh primary executions are suitable training data."""
    schedule = data['case_schedule']
    rec = schedule['predictions'][cid - 1]
    if rec['workers'] != 1 or seconds <= 0 or schedule['missing_lengths']:
        return None
    return dict(schema=SCHEMA, profile=schedule['profile'], case=cid, cpus=cpus,
                seconds=seconds, features=rec['features'])
