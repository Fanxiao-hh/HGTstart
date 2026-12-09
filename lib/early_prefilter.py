"""Evaluate and replay the first-round MAIN and EX evidence before pool construction."""
from functools import lru_cache
import gzip
import json
import math
from pathlib import Path
import re
import runpy

POLICY = 'main-ex-before-pool-v2-species'
STEP0_CORE_BYPASS_REASON = 'step0_core_bypass'
pf = runpy.run_path(str(Path(__file__).with_name('prefilter')))
SCORE = re.compile(r'Score\s*=\s*([\d.eE+-]+)\s*bits.*?Expect\s*=\s*([\d.eE+-]+)')
NID = re.compile(r'(?:^|\.)(n_\d+@@\d+)$')


@lru_cache(maxsize=1)
def taxonomy(db, cache):
    directory = pf['find_taxdump_dir'](db)
    if not directory:
        return {}, {}, {}
    Path(cache).mkdir(parents=True, exist_ok=True)
    return pf['load_taxonomy'](directory, str(cache))


def hit_rows(path):
    """Stream exact subject ID, bit-score text and E-value text from either archive format."""
    path = Path(path)
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as stream:
        if path.name.endswith('.tsv.gz'):
            if stream.readline().rstrip('\n') != 'subject\tbitscore\tevalue':
                raise ValueError('unsupported_hit_format')
            for line in stream:
                fields = line.rstrip('\n').split('\t')
                if len(fields) != 3 or not all(fields):
                    raise ValueError('incomplete_hit')
                yield tuple(fields)
            return
        subject = None
        for line in stream:
            if line.startswith('>'):
                if subject is not None:
                    raise ValueError('incomplete_hit')
                tokens = line[1:].split()
                if not tokens:
                    raise ValueError('missing_subject')
                subject = tokens[0]
            elif subject is not None:
                m = SCORE.search(line)
                if m:
                    yield subject, m[1], m[2]
                    subject = None
                elif line.strip():
                    raise ValueError('unsupported_hit_format')
            elif line.strip():
                raise ValueError('unsupported_hit_format')
        if subject is not None:
            raise ValueError('incomplete_hit')


def evaluate(query, inputs, host, taxonomy_data, thresholds, rank_limit, boundary='0', skip=-1, delta_rule=None, min_rank=None):
    parent, rank, names = taxonomy_data
    record = dict(policy=POLICY, query=query, decision='unresolved', reason='', levels=[])
    if min_rank and str(min_rank).lower() not in ('none', '0', ''):
        record['min_rank'] = str(min_rank).lower()
    def unresolved(reason):
        record['reason'] = reason
        return record
    if host not in parent:
        return unresolved('unknown_host')
    levels = pf['survey_levels'](host, rank_limit, parent, rank, str(boundary), int(skip), min_rank=min_rank)
    if not levels:
        return unresolved('missing_taxonomic_boundary')
    # Old off checkpoints concatenate buckets and omit their individual residue counts.
    # E/size is bounded by E/2^64 and E for every representable nonempty database.
    # Propagate the bounds through AI. Never decide by comparing raw bucket E-values.
    best = {}
    if not inputs or any(not Path(f).is_file() for f in inputs):
        return unresolved('missing_search_file')
    for path in inputs:
        try:
            for subject, score_text, evalue_text in hit_rows(path):
                score, ev = float(score_text), float(evalue_text)
                if not all(math.isfinite(v) and v >= 0 for v in (score,ev)):
                    return unresolved('invalid_score')
                match = NID.search(subject)
                key = match[1] if match else subject
                tid = key.rsplit('@@',1)[-1]
                if tid not in parent:
                    return unresolved('unknown_subject_taxid')
                old = best.get(key)
                if old is None or score > old[0]:
                    best[key] = score,ev
                elif score == old[0]:
                    best[key] = score,min(ev,old[1])
        except ValueError as exc:
            return unresolved(str(exc))
    bits, raw = {}, {}
    for key,(score,ev) in best.items():
        t = key.rsplit('@@',1)[-1]
        bits.setdefault(t,[]).append(score)
        if delta_rule is None:
            raw.setdefault(t,[]).append(ev)
    rows, _, _ = pf['compute_ladder'](query,bits,raw,raw,levels,parent,rank,names,
                                       (thresholds[0],-1,thresholds[2]),bits_only=delta_rule is not None)
    pass_any = uncertain = informative = insufficient_species = False
    for (sk,inc), row in zip(levels,rows):
        if row['hU'] == 'NA':
            record['levels'].append(dict(skip=sk, ingroup=inc, hU='NA', CHS='NA',
                winner=row['winner'], AI_low='NA', AI_high='NA', passed=False,
                balanced={k:row[k] for k in pf['BALANCED_COLUMNS']},
                result=pf['make_row'](query,row,parent,rank,names),
                annotation=pf['make_annot'](query,row,parent,rank,names)))
            continue
        if delta_rule is not None:
            record['levels'].append(dict(skip=sk,ingroup=inc,hU=row['hU'],CHS='NA',winner='NA',
                AI_low='NA',AI_high='NA',passed=False,balanced={k:row[k] for k in pf['BALANCED_COLUMNS']},
                result=pf['make_row'](query,row,parent,rank,names),annotation=pf['make_annot'](query,row,parent,rank,names)))
            continue
        informative = True
        pure_ingroup = (row['SPECIES_EVIDENCE'] == 'in_only' and row['BIT_OUT'] == 0)
        insufficient_species |= (row['SPECIES_EVIDENCE'] != 'two_sided' and not pure_ingroup)
        # Missing side has the EGT baseline of one, independent of database size.
        eps = pf['EPS']
        ei,eo = row['EVAL_IN'],row['EVAL_OUT']
        lo_i = ei / 2**64 if row['BIT_IN'] else 1.
        lo_o = eo / 2**64 if row['BIT_OUT'] else 1.
        low = math.log10(lo_i+eps)-math.log10(eo+eps)
        high = math.log10(ei+eps)-math.log10(lo_o+eps)
        base = row['candidate']
        threshold = thresholds[1]
        pass_any |= base and (threshold == -1 or low >= threshold)
        uncertain |= base and threshold != -1 and low < threshold <= high
        display = row.copy()
        display['AI'] = low if low == high else 'NA'
        display['AIS'] = 'NA'
        record['levels'].append(dict(skip=sk,ingroup=inc,hU=row['hU'],CHS=row['CHS'],
                                     winner=row['winner'],AI_low=low,AI_high=high,
                                     balanced={k:row[k] for k in pf['BALANCED_COLUMNS']},
                                     result=pf['make_row'](query,display,parent,rank,names),
                                     annotation=pf['make_annot'](query,display,parent,rank,names),
                                     passed=base and (threshold == -1 or low >= threshold)))
    record['subjects'] = len(best)
    if delta_rule is not None:
        return apply_delta(record,delta_rule[0],thresholds[0],delta_rule[1])
    if pass_any:
        record.update(decision='pass',reason='thresholds_met')
    elif insufficient_species:
        return unresolved('insufficient_species_on_one_or_both_sides')
    elif not informative or uncertain:
        return unresolved('AI_interval_crosses_threshold' if uncertain else 'no_classifiable_hit')
    else:
        record.update(decision='reject', reason='thresholds_not_met')
    return record


def make_core_bypass_record(query, members=None):
    """Build a deterministic prefilter rejection receipt for a pure Step-0 CORE subgroup."""
    member_list = list(members) if members is not None else [query]
    return dict(
        policy=POLICY,
        query=query,
        decision='reject',
        reason=STEP0_CORE_BYPASS_REASON,
        core_bypass=True,
        core_skipped_members=len(member_list),
        members=member_list,
        all_bucket_hits=True,
        subjects=0,
        levels=[],
    )


def write(path, record):
    path = Path(path)
    tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(record, sort_keys=True)+'\n')
    tmp.replace(path)

def report(records, directory, prefix, summary_path=None):
    """Regenerate public score tables and optional prefilter telemetry summary from committed receipts."""
    from contextlib import ExitStack
    import csv
    directory = Path(directory)
    directory.mkdir(parents=True,exist_ok=True)
    def legacy_padding(row, header):
        return row + ['NA'] * (len(header) - len(row))

    total_reps = passed = rejected = unresolved = 0
    core_skipped = core_skipped_reps = 0
    with ExitStack() as stack:
        writers = []
        for suffix,header in [('results.txt',pf['HEADER']),('candidates.txt',pf['HEADER']),('annot.tsv',pf['ANN_HEADER'])]:
            path = directory/(prefix+'.HGT_prefilter_'+suffix)
            stream = stack.enter_context(path.open('w'))
            table = csv.writer(stream,delimiter='\t',lineterminator='\n')
            table.writerow(header)
            writers.append(table)
        for rec in records:
            total_reps += 1
            dec = rec.get('decision')
            if dec == 'pass':
                passed += 1
            elif dec == 'reject':
                rejected += 1
            else:
                unresolved += 1
            if rec.get('core_bypass') or rec.get('reason') == STEP0_CORE_BYPASS_REASON:
                core_skipped_reps += 1
                m_cnt = rec.get('core_skipped_members')
                if isinstance(m_cnt, int) and m_cnt > 0:
                    core_skipped += m_cnt
                else:
                    core_skipped += max(1, len(rec.get('members') or ()))
            levels = rec['levels']
            for level in levels:
                writers[0].writerow(legacy_padding(level['result'],pf['HEADER']))
            if levels:
                best = max(levels,key=lambda level:(level['passed'],level['hU'] if level['hU'] != 'NA' else -math.inf))
                if rec['decision']=='pass':
                    writers[1].writerow(legacy_padding(best['result'],pf['HEADER']))
                writers[2].writerow(legacy_padding(best['annotation'],pf['ANN_HEADER']))
            else:
                writers[2].writerow([rec['query']]+['NA']*(len(pf['ANN_HEADER'])-1))
    summary = dict(
        policy=POLICY,
        prefix=prefix,
        total_representatives=total_reps,
        passed=passed,
        rejected=rejected,
        unresolved=unresolved,
        core_skipped=core_skipped,
        core_skipped_representatives=core_skipped_reps,
        homology_rejected_representatives=max(0, rejected - core_skipped_reps),
    )
    if summary_path is not None:
        write(summary_path, summary)
    return summary


def apply_delta(record, n, hu, cutoff):
    """Use one rule for the live gate, off replay and resumed trees."""
    if n not in (1,3,5,10) or not math.isfinite(hu) or not math.isfinite(cutoff):
        raise ValueError('Invalid hU or delta gate')
    record['rule'] = dict(metric='balanced_delta',n=n,hu=hu,delta_gt=cutoff)
    if not record['levels']:
        return record
    uncertain = informative = False
    for level in record['levels']:
        if level['hU'] == 'NA':
            level['passed'] = False
            continue
        informative = True
        bal = level['balanced']
        m = bal['M_'+str(n)]
        valid = isinstance(m,int) and m > 0
        bit_out = level['result'][6] if len(level.get('result', ())) > 6 else None
        pure_ingroup = (bal.get('SPECIES_EVIDENCE') == 'in_only'
                        and bal.get('OUT_SPECIES') == 0
                        and bit_out in (0, 0.0, '0', '0.0', '0.00'))
        uncertain |= (not valid and not pure_ingroup)
        level['passed'] = bool(valid and (hu == -1 or level['hU'] >= hu)
                               and bal['DELTA_'+str(n)] > cutoff)
    if not informative:
        record.update(decision='unresolved', reason='no_classifiable_hit')
        return record
    if any(level['passed'] for level in record['levels']):
        record.update(decision='pass', reason='balanced_thresholds_met')
    elif uncertain:
        record.update(decision='unresolved', reason='insufficient_two_sided_species_evidence')
    else:
        record.update(decision='reject', reason='balanced_thresholds_not_met')
    return record


def re_evaluate_record(record, pfhu, pfai, pfchs, pdelta=None, pdelta_n=3):
    """Re-score an existing `.prefilter.json` ladder record in memory under updated thresholds.

    Returns a new gate dict if `record` holds complete ladder metrics for the requested mode,
    or `None` if raw first-round search replay is required.
    """
    import copy
    if not isinstance(record, dict) or record.get('policy') != POLICY:
        return None
    if record.get('core_bypass') or record.get('reason') == STEP0_CORE_BYPASS_REASON:
        return copy.deepcopy(record)
    if not record.get('all_bucket_hits'):
        return None
    rec = copy.deepcopy(record)
    levels = rec.get('levels')
    if not isinstance(levels, list):
        return None
    # Unresolved pre-ladder errors (unknown_host, missing_taxonomic_boundary, missing_search_file, etc.)
    if not levels and rec.get('decision') == 'unresolved':
        return rec
    if pdelta is not None:
        return apply_delta(rec, int(pdelta_n), float(pfhu), float(pdelta))
    # Classic (pfhu, pfai, pfchs) ladder mode requires non-NA CHS / AI_low / AI_high on informative levels
    rec.pop('rule', None)
    hu_t, ai_t, chs_t = float(pfhu), float(pfai), float(pfchs)
    pass_any = uncertain = informative = insufficient_species = False
    for level in levels:
        if level.get('hU') == 'NA':
            level['passed'] = False
            continue
        if level.get('CHS') == 'NA' or level.get('AI_low') == 'NA' or level.get('AI_high') == 'NA':
            return None
        informative = True
        bal = level.get('balanced') or {}
        bit_out = level['result'][6] if len(level.get('result', ())) > 6 else None
        pure_ingroup = (bal.get('SPECIES_EVIDENCE') == 'in_only'
                        and bit_out in (0, 0.0, '0', '0.0', '0.00'))
        insufficient_species |= (bal.get('SPECIES_EVIDENCE') != 'two_sided' and not pure_ingroup)
        base = (bal.get('SPECIES_EVIDENCE') == 'two_sided'
                and level.get('winner') == 'OUTGROUP'
                and (hu_t == -1 or float(level['hU']) >= hu_t)
                and (chs_t == -1 or float(level['CHS']) >= chs_t))
        low = float(level['AI_low'])
        high = float(level['AI_high'])
        passed = bool(base and (ai_t == -1 or low >= ai_t))
        level['passed'] = passed
        pass_any |= passed
        uncertain |= bool(base and ai_t != -1 and low < ai_t <= high)
    if pass_any:
        rec.update(decision='pass', reason='thresholds_met')
    elif insufficient_species:
        rec.update(decision='unresolved', reason='insufficient_species_on_one_or_both_sides')
    elif not informative or uncertain:
        rec.update(decision='unresolved', reason='AI_interval_crosses_threshold' if uncertain else 'no_classifiable_hit')
    else:
        rec.update(decision='reject', reason='thresholds_not_met')
    return rec
