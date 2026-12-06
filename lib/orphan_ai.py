"""Opt-in orphan AI pseudocount rescue (`--orphan-ai-pseudocount`, default off).

nestedin13c reports `AI(CHE) = NA(NA)` when a candidate has no recipient ingroup
homolog (E_in undefined). When explicitly enabled, this module restores the
standard pseudocount E_in = 1.0 for such orphan rows only, giving
AI = -log10(E_out), and fills the remaining directional metrics with their
mathematically sound orphan values:

  * hU  = out_sc - 0.0  (no ingroup score)
  * CHE = 100.0         (no ingroup E-value to beat)
  * CHS = 100.0         (no ingroup score to beat)
  * hBL = 100.0         (no ingroup patristic distance to beat)
  * CHBL = 100.0        (no ingroup leaf to be closer than)

The rescue only applies when:

  * AI is literally NA (finite AI values, including negative ones, are untouched
    and finite AI < 0 therefore stays rejected);
  * every other metric rejection is only a missing value that this module can
    populate (CHE/CHS/HU/HBL; CHBL is diagnostic-only for -minCH);
  * the best outgroup hit (MSMH_OUT, the E_out source) belongs to an allowed
    microbial domain and is not a self-clade leak;
  * E_out and out_sc are verified from the native BLAST evidence and
    E_out <= max_eout;
  * the restored finite metrics still satisfy every non-zero
    -minAI / -minHU / -minHBL / -minCH.

Rescued rows are written to HGT_orphan_ai_rescue.tsv and still have to pass the
regular eukaryotic flanking/context filter (HGT_context_filter); --nofilter
never retains a rescued row.
"""
import argparse
import csv
import math
import os
import re
from pathlib import Path

POLICY = 'orphan-ai-pseudocount-ein1-v2'
AUDIT = 'HGT_orphan_ai_rescue.tsv'
DEFAULT_MAX_EOUT = 1e-10
DEFAULT_DOMAINS = 'Bacteria,Archaea,Fungi,Viruses'
FINAL_COLUMN = 'OrphanAIPseudocount'
AUDIT_COLUMNS = ['GeneName', 'Role', 'PartnerNode', 'MSMH_OUT', 'E_out', 'OutScore',
                 'PseudoAI', 'PseudoHU', 'PseudoHBL', 'PseudoCHE', 'PseudoCHS', 'PseudoCHBL',
                 'Status', 'Policy', 'MaxEout', 'Domains']
_RESCUABLE_MISSING = {'missing_or_nonfinite_' + m for m in ('AI', 'CHE', 'HU', 'CHS', 'HBL', 'CHBL')}


def max_eout_value(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError('must be a finite number in (0, 1]')
    if not math.isfinite(number) or not 0 < number <= 1:
        raise argparse.ArgumentTypeError('must be a finite number in (0, 1]')
    return number


def parse_domains(value):
    items = [d.strip() for d in str(value or '').split(',') if d.strip()]
    if not items:
        raise argparse.ArgumentTypeError('at least one donor domain is required')
    return ','.join(items)


def add_cli_options(parser):
    parser.add_argument('--orphan-ai-pseudocount', dest='orphan_ai_pseudocount', action='store_true', default=False,
                        help=argparse.SUPPRESS)
    parser.add_argument('--orphan-ai-max-eout', dest='orphan_ai_max_eout', type=max_eout_value,
                        default=DEFAULT_MAX_EOUT, help=argparse.SUPPRESS)
    parser.add_argument('--orphan-ai-donor-domains', dest='orphan_ai_donor_domains', type=parse_domains,
                        default=DEFAULT_DOMAINS, help=argparse.SUPPRESS)


def forward_args(args):
    """Command-line fragment for child inferHGT calls (empty unless enabled)."""
    if not getattr(args, 'orphan_ai_pseudocount', False):
        return []
    return ['--orphan-ai-pseudocount',
            '--orphan-ai-max-eout', repr(float(getattr(args, 'orphan_ai_max_eout', DEFAULT_MAX_EOUT))),
            '--orphan-ai-donor-domains', str(getattr(args, 'orphan_ai_donor_domains', DEFAULT_DOMAINS))]


def policy_signature(args):
    if not getattr(args, 'orphan_ai_pseudocount', False):
        return None
    return {'policy': POLICY, 'max_eout': float(getattr(args, 'orphan_ai_max_eout', DEFAULT_MAX_EOUT)),
            'domains': str(getattr(args, 'orphan_ai_donor_domains', DEFAULT_DOMAINS))}


def label_domain_terms(label):
    head = (label or '').split('--', 1)[0]
    return {t.strip().lower() for t in head.split('.') if t.strip()}


def _field_value(field):
    before = (field or '').partition('(')[0].strip()
    try:
        number = float(before)
    except ValueError:
        return None
    return number if math.isfinite(number) else None


_REFSEQ_DIR_CACHE = {}
_NID_TAIL_RE = re.compile(r'(n_+\d+@@\d+)$')


def _indexed_refseq_files(root: Path, qabbr: str):
    try:
        st = root.stat()
        key = (str(root), st.st_mtime_ns, st.st_ino)
    except OSError:
        return []
    cached = _REFSEQ_DIR_CACHE.get(key)
    if cached is None:
        raw_sufs = ('_2refseq_ex', '_2refseq_hmm', '_2refseq')
        by_q = {}
        all_names = []
        try:
            for n in os.listdir(root):
                if n.startswith('.') or not n.endswith(raw_sufs):
                    continue
                all_names.append(n)
                for rs in raw_sufs:
                    if n.endswith(rs):
                        stem = n[:-len(rs)]
                        by_q.setdefault(stem, []).append(n)
                        m = _NID_TAIL_RE.search(stem)
                        if m and m.group(1) != stem:
                            by_q.setdefault(m.group(1), []).append(n)
                        break
        except OSError:
            pass
        all_names.sort()
        for lst in by_q.values():
            lst.sort()
        cached = (all_names, by_q)
        _REFSEQ_DIR_CACHE[key] = cached
    all_names, by_q = cached
    if not all_names:
        return []
    if qabbr in by_q:
        return [root / n for n in by_q[qabbr] if (root / n).is_file()]
    if _NID_TAIL_RE.fullmatch(qabbr):
        return []
    suffixes = (qabbr + '_2refseq_ex', qabbr + '_2refseq_hmm', qabbr + '_2refseq')
    return [root / n for n in all_names if n.endswith(suffixes) and (root / n).is_file()]


def _blast_evidence(filesdir_roots, qabbr):
    """Mirror nestedin13c load_blast(): first HSP per subject; later files overwrite.

    Returns ``{subject_full_or_nid: {'evalue': float, 'score': float}}``.
    """
    records = {}
    for root in filesdir_roots:
        root = Path(root)
        if not root.is_dir():
            continue
        merged = root / (qabbr + '_2refseq_merged')
        if merged.is_file():
            files = [merged]
        else:
            files = _indexed_refseq_files(root, qabbr)
        if not files:
            continue
        for path in files:
            subject, pending = None, False
            with open(path, errors='replace') as stream:
                for line in stream:
                    line = line.rstrip('\r\n')
                    if line.startswith('>'):
                        at = line.rfind('@')
                        sp = line.find(' ', at) if at >= 0 else line.find(' ')
                        subject = (line[1:sp] if sp != -1 else line[1:]).strip()
                        pending = True
                    if ' Score = ' not in line or not pending:
                        continue
                    # Score: between first '=' and first 'b' (e.g. " Score = 180 bits ...").
                    eq = line.find('=')
                    bpos = line.find('b', 0)
                    score_text = (line[eq + 1:bpos] if eq >= 0 and bpos > eq else '').strip()
                    try:
                        score = float(score_text) if score_text else None
                    except ValueError:
                        score = None
                    # E-value: after first comma, same parser as nestedin13c.
                    comma = line.find(',')
                    if comma < 0:
                        continue
                    eq2 = line.find('=', comma)
                    nxt = line.find(',', comma + 1)
                    text = (line[eq2 + 1:nxt] if nxt > eq2 else line[eq2 + 1:]).strip()
                    try:
                        if 'e' in text:
                            mant, _, exp = text.partition('e')
                            ev = (float(mant) if mant.strip() else 0.0) * (10.0 ** float(exp))
                        else:
                            ev = float(text)
                    except ValueError:
                        ev = None
                    if ev is not None and subject:
                        records[subject] = {'evalue': ev, 'score': score}
                    pending = False
        return records
    return records


class Policy:
    def __init__(self, max_eout=DEFAULT_MAX_EOUT, domains=DEFAULT_DOMAINS, self_leak=None):
        self.max_eout = max_eout_value(max_eout)
        self.domains_text = parse_domains(domains)
        self.domains = {d.lower() for d in self.domains_text.split(',')}
        self.self_leak = self_leak
        self._qid = {}
        self._full_to_nid = {}
        self._loaded = set()

    @classmethod
    def from_args(cls, args, self_leak=None):
        if not getattr(args, 'orphan_ai_pseudocount', False):
            return None
        return cls(getattr(args, 'orphan_ai_max_eout', DEFAULT_MAX_EOUT),
                   getattr(args, 'orphan_ai_donor_domains', DEFAULT_DOMAINS), self_leak=self_leak)

    def preload_from_table(self, filedir, table_path):
        """Single-pass pre-collection of all candidate orphan query/outgroup IDs so
        large Database_sequences_id.txt is streamed at most ONCE instead of O(N_orphans) times."""
        wanted = set()
        try:
            with open(table_path, errors='replace') as stream:
                for line in stream:
                    if not line or line.startswith('#'):
                        continue
                    parts = line.rstrip('\r\n').split('\t')
                    if len(parts) < 12:
                        continue
                    if (parts[8] or '').partition('(')[0].strip() != 'NA':
                        continue
                    msmh_out = parts[6]
                    if not msmh_out or msmh_out in ('NA', '.'):
                        continue
                    if not (label_domain_terms(msmh_out) & self.domains):
                        continue
                    wanted.add(parts[0])
                    wanted.add(msmh_out)
        except OSError:
            return
        if wanted:
            self._load_ids(filedir, wanted)

    def _load_ids(self, filedir, wanted):
        """Map full labels -> abbreviations (nid) from the run's ID tables, streaming."""
        dir_key = str(Path(filedir).resolve())
        checked = self.__dict__.setdefault('_checked_by_dir', {}).setdefault(dir_key, set())
        need = {w for w in wanted if w and w not in self._full_to_nid and w not in checked}
        if not need:
            return
        remaining = set(need)
        roots = [Path(filedir), Path(filedir).parent]
        for root in roots:
            for name in ('Query_sequences_id.txt', 'Database_sequences_id.txt'):
                path = root / name
                if not path.is_file():
                    continue
                with open(path, errors='replace') as stream:
                    for line in stream:
                        tab1 = line.find('\t')
                        if tab1 < 0:
                            continue
                        tab2 = line.find('\t', tab1 + 1)
                        full = line[tab1 + 1:tab2] if tab2 >= 0 else line[tab1 + 1:].rstrip('\r\n')
                        if full in remaining:
                            self._full_to_nid.setdefault(full, line[:tab1])
                            remaining.discard(full)
                            if not remaining:
                                checked.update(need)
                                return
        checked.update(need)

    def evidence(self, filedir, query_full, out_full):
        self._load_ids(filedir, {query_full, out_full})
        qabbr = self._full_to_nid.get(query_full)
        if not qabbr:
            return None
        filedir = Path(filedir)
        roots = [filedir / 'filesdir', filedir / '_run']
        records = _blast_evidence(roots, qabbr)
        if not records:
            return None
        oabbr = self._full_to_nid.get(out_full)
        for key in (oabbr, out_full):
            if key and key in records:
                return records[key]
        return None

    def eout(self, filedir, query_full, out_full):
        record = self.evidence(filedir, query_full, out_full)
        return record['evalue'] if record and record.get('evalue') is not None else None

    def evaluate(self, filedir, parts, reasons, thresholds):
        """Return (rescued_line_or_None, audit_row)."""
        fullname, role = parts[0], parts[1]
        partner = parts[4] if role == 'asDonor' else parts[2]
        msmh_out = parts[6]
        row = {'GeneName': fullname, 'Role': role, 'PartnerNode': partner, 'MSMH_OUT': msmh_out,
               'E_out': 'NA', 'OutScore': 'NA', 'PseudoAI': 'NA', 'PseudoHU': 'NA',
               'PseudoHBL': 'NA', 'PseudoCHE': 'NA', 'PseudoCHS': 'NA', 'PseudoCHBL': 'NA',
               'Status': '', 'Policy': POLICY, 'MaxEout': repr(self.max_eout), 'Domains': self.domains_text}
        min_ai, min_hu, min_hbl, min_ch = thresholds

        def done(status):
            row['Status'] = status
            return None, row

        if 'missing_or_nonfinite_AI' not in reasons or (parts[8] or '').partition('(')[0].strip() != 'NA':
            return done('not_orphan')
        if any(r not in _RESCUABLE_MISSING for r in reasons):
            return done('other_metric_rejection')
        if not msmh_out or msmh_out in ('NA', '.'):
            return done('no_outgroup_partner')
        if not (label_domain_terms(msmh_out) & self.domains):
            return done('partner_domain_not_allowed')
        if self.self_leak is not None and self.self_leak(fullname, msmh_out):
            return done('self_clade_leak')
        record = self.evidence(filedir, fullname, msmh_out)
        if record is None:
            return done('eout_unverified')
        ev = record.get('evalue')
        out_sc = record.get('score')
        if ev is None:
            return done('eout_unverified')
        if out_sc is None:
            return done('outgroup_score_unverified')
        row['E_out'] = repr(ev)
        row['OutScore'] = repr(out_sc)
        if not ev <= self.max_eout:
            return done('eout_above_max')
        ai = round(math.log10(1.0 + 1e-200) - math.log10(ev + 1e-200), 2)
        hu = round(float(out_sc) - 0.0, 2)
        hbl = 100.0
        che = chs = chbl = 100.0
        row['PseudoAI'] = repr(ai)
        row['PseudoHU'] = repr(hu)
        row['PseudoHBL'] = repr(hbl)
        row['PseudoCHE'] = repr(che)
        row['PseudoCHS'] = repr(chs)
        row['PseudoCHBL'] = repr(chbl)
        if ai < min_ai:
            return done('pseudo_ai_below_minAI')
        if hu < min_hu:
            return done('orphan_hU_below_minHU')
        if hbl < min_hbl:
            return done('orphan_hBL_below_minHBL')
        if min(che, chs) < min_ch:
            return done('orphan_CH_below_minCH')
        new = list(parts)
        new[8] = '%s(%s)' % ('%g' % ai, '%g' % che)
        new[9] = '%s(%s)' % ('%g' % hu, '%g' % chs)
        new[10] = '%s(%s)' % ('%g' % hbl, '%g' % chbl)
        row['Status'] = 'rescued'
        return '\t'.join(new), row


def write_audit(filedir, rows):
    path = Path(filedir) / AUDIT
    tmp = path.with_name('.' + path.name + '.tmp.%d' % os.getpid())
    with open(tmp, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=AUDIT_COLUMNS, delimiter='\t')
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    os.replace(tmp, path)
    return path


def rescued_genes(*dirs):
    genes = set()
    for d in dirs:
        if not d:
            continue
        path = Path(d) / AUDIT
        if path.is_file():
            with open(path) as stream:
                for row in csv.DictReader(stream, delimiter='\t'):
                    if row.get('Status') == 'rescued':
                        genes.add(row['GeneName'])
    return genes


def append_final_column(final_file, genes):
    """Append/refresh OrphanAIPseudocount yes/no on HGT_final_info.txt (enabled runs only)."""
    path = Path(final_file)
    if not path.is_file():
        return 0
    lines = path.read_text().splitlines()
    if not lines:
        return 0
    header = lines[0].split('\t')
    if FINAL_COLUMN in header:
        idx = header.index(FINAL_COLUMN)
    else:
        idx = None
        header.append(FINAL_COLUMN)
    out = ['\t'.join(header)]
    count = 0
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = line.split('\t')
        flag = 'yes' if fields[0] in genes else 'no'
        count += flag == 'yes'
        if idx is None:
            fields.append(flag)
        else:
            while len(fields) <= idx:
                fields.append('NA')
            fields[idx] = flag
        out.append('\t'.join(fields))
    tmp = path.with_name('.' + path.name + '.orphan.%d' % os.getpid())
    tmp.write_text('\n'.join(out) + '\n')
    os.replace(tmp, path)
    return count
