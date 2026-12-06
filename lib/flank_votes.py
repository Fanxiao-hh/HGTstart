"""Rank distinct non-host subjects and require three concordant ranks in five."""
from collections import Counter
from math import isfinite
from pathlib import Path
import re

POLICY = 'flank-mmseqs-s5.7-top5-majority-v1'
SUBJECT = re.compile(r'n_+\d+@@(\d+)\b')
SCORE = re.compile(r'\bScore\s*=\s*([\d.eE+-]+)\s*bits\b')


def vote(hits, host, rank_of, truncated_at=None, final=False):
    subjects = {}
    for subject, tid, score in hits:
        if tid == str(host) or not isfinite(score) or score <= 0:
            continue
        previous = subjects.get(subject)
        if previous and previous[1] != tid:
            raise ValueError('Inconsistent taxid for subject ' + subject)
        if previous is None or score > previous[0]:
            subjects[subject] = (score, tid)
    ordered = sorted(subjects, key=lambda s: (-subjects[s][0], s))
    top = [(s, *subjects[s]) for s in ordered[:5]]
    result = dict(reason='insufficient_hits', bits=top[0][1] if top else 0,
                  taxids=[], top=top, support=0, policy=POLICY)
    host_rank = rank_of(str(host))
    def side(tid):
        rank = rank_of(tid) if tid else None
        if rank in (None, '', 'NA', 'N/A') or host_rank in (None, '', 'NA', 'N/A'):
            return None
        return rank == host_rank
    votes = Counter(side(tid) for _,_,tid in top)
    same, other = votes[True], votes[False]
    result.update(same_votes=same, other_votes=other, unclassified=votes[None])
    if final:
        result['reason'] = 'same' if same > other else 'foreign' if other > same else 'not_passed'
    elif len(top) == 5:
        cutoff = top[-1][1]
        tied = [side(tid) for score,tid in subjects.values() if score==cutoff]
        fixed = sum(side(tid) is True for score,tid in subjects.values() if score>cutoff)
        free = sum(1 for _,score,_ in top if score==cutoff)
        guaranteed = fixed + max(0,free-sum(v is not True for v in tied))
        result['reason'] = ('truncated_tie' if truncated_at is not None and truncated_at>=cutoff
                            else 'same' if guaranteed>=3 else 'needs_thin')
    if result['reason'] in ('same','foreign'):
        winner = result['reason']=='same'
        result.update(support=votes[winner],taxids=sorted({tid for _,_,tid in top if side(tid)==winner}))
    return result


def merged_vote(directory, nid, host, rank_of):
    base = Path(directory)
    path = base/(nid + '_2refseq_merged')
    if not path.is_file() and base.name == 'filesdir' and (base.parent / '_run' / (nid + '_2refseq_merged')).is_file():
        base = base.parent / '_run'
        path = base/(nid + '_2refseq_merged')
    if not path.is_file():
        return None
    import json
    quality_path = base/(nid + '_2refseq_quality.json')
    if quality_path.is_file():
        quality = json.loads(quality_path.read_text())
        if quality.get('status') == 'unassessed':
            return dict(reason='unassessed',status='unassessed',bits=None,taxids=[],quality=quality)
    def records():
        subject = ''
        with path.open() as stream:
            for line in stream:
                if line.startswith('>'):
                    subject = line[1:].strip().split()[0]
                    match = SUBJECT.search(subject)
                    tid = match.group(1) if match else ''
                elif subject:
                    score = SCORE.search(line)
                    if score:
                        yield subject, tid, float(score.group(1))
    return vote(records(), host, rank_of, final=True)
