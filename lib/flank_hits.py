"""Select all co-best nonhost subjects from original score-bearing search output."""
import math
from pathlib import Path
import re

MERGED = '_2refseq_merged'
SUBJECT = re.compile(r'n_+\d+@@(\d+)\b')
BITS = re.compile(r'\bScore\s*=\s*([\d.eE+-]+)\s*bits\b')


def best_hits(directory, nid, host, *, merged_only=False):
    """Return (searched round two, max bits, {taxid: subject})."""
    base = Path(directory)
    merged = base / (nid + MERGED)
    if not merged.is_file() and base.name == 'filesdir' and (base.parent / '_run' / (nid + MERGED)).is_file():
        merged = base.parent / '_run' / (nid + MERGED)
    combined = merged.is_file()
    suffixes = (MERGED,) if combined or merged_only else ('_2refseq_ex', '_2refseq_hmm', '_2refseq')
    best = 0.0
    subjects = {}
    for suffix in suffixes:
        path = merged if suffix == MERGED and combined else base / (nid + suffix)
        if not path.is_file() and base.name == 'filesdir':
            alt = base.parent / '_run' / (nid + suffix)
            if alt.is_file():
                path = alt
        if not path.is_file():
            continue
        taxid = None
        with path.open() as stream:
            for line in stream:
                if line.startswith('>'):
                    name = line[1:].strip()
                    match = SUBJECT.search(name)
                    taxid = match.group(1) if match else None
                elif taxid and taxid != str(host):
                    score = BITS.search(line)
                    if score:
                        value = float(score.group(1))
                        if not math.isfinite(value) or value <= 0 or value < best:
                            continue
                        if value > best:
                            subjects.clear()
                            best = value
                        subjects[taxid] = min(name, subjects.get(taxid, name))
    return combined, best, subjects


def consensus_taxid(taxa, host_rank, rank_of):
    """Return a reproducible witness when all co-best hits give the same call."""
    calls = set()
    for tid in taxa:
        rank = rank_of(tid)
        if rank in (None, '', 'NA', 'N/A') or host_rank in (None, '', 'NA', 'N/A'):
            return None
        calls.add(rank == host_rank)
    return min(taxa) if len(calls) == 1 else None


def add_sampling_options(parser):
    for name, default in [('tt', None), ('py', 100), ('cs', 50), ('sf', 10)]:
        parser.add_argument('-' + name, type=int, default=default)


def sampling_flags(args):
    flags = []
    for name in ('tt', 'py', 'cs', 'sf'):
        value = getattr(args, name)
        if value is not None:
            flags.extend(['-' + name, str(value)])
    return flags
