"""Opt-in post-hoc IQ-TREE AU topology test for final HGT candidates (`--au-test`).

For every row of HGT_final_info.txt the retained per-query alignment is located,
a vertical-inheritance null constraint H0 is built (the query plus every other
sequence of the query's recipient clade forms one monophyletic group), and

  1. an unconstrained ML tree and a constrained H0 tree are inferred with the
     same model (IQ-TREE `-g` for H0);
  2. both topologies are compared with `-z trees -zb <replicates> -au -n 0`.

AU_Test_Status, AU_Delta_lnL (lnL loss of H0 vs the best tree), AU_p_Value
(p-AU of H0) and AU_Reject_Vertical_H0 (p-AU < alpha) are appended to the final
table and HGT_au_test_summary.tsv is written. Rows lacking an alignment or a
definable constraint are recorded (SKIPPED_*) and never stop Step 2.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

if __package__:
    from .taxonomy_canonical import canonical_clade_for_leaf
else:
    from taxonomy_canonical import canonical_clade_for_leaf

SUMMARY = 'HGT_au_test_summary.tsv'
FINAL_COLUMNS = ['AU_Test_Status', 'AU_Delta_lnL', 'AU_p_Value', 'AU_Reject_Vertical_H0']
SUMMARY_COLUMNS = ['GeneName', 'Shortname', 'AU_Test_Status', 'AU_Delta_lnL', 'AU_p_Value',
                   'AU_Reject_Vertical_H0', 'lnL_ML', 'lnL_H0', 'Sequences', 'IngroupWithQuery',
                   'Outgroup', 'Replicates', 'Alpha', 'Model', 'Alignment', 'Detail']
MODEL = 'LG'


def add_cli_options(parser):
    parser.add_argument('--au-test', dest='au_test', action='store_true', default=False,
                        help='opt-in: post-hoc IQ-TREE AU test of vertical H0 on final HGT rows (default off)')
    parser.add_argument('--au-replicates', dest='au_replicates', type=_positive_int, default=10000,
                        help='RELL replicates for -zb (default 10000)')
    parser.add_argument('--au-threads', dest='au_threads', type=_positive_int, default=None,
                        help='parallel AU jobs (default: -th x -pj)')


def _positive_int(value):
    try:
        number = int(value)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError('must be an integer >= 1')
    if number < 1:
        raise argparse.ArgumentTypeError('must be an integer >= 1')
    return number


def _norm(name):
    return re.sub(r'--(\d+)$', r'@@\1', name.strip())


def parse_alignment(text):
    lines = [line.rstrip('\r') for line in text.splitlines() if line.strip()]
    rows = []
    if lines and lines[0].startswith('>'):
        for line in lines:
            if line.startswith('>'):
                rows.append([line[1:].strip(), ''])  # taxonomy labels may contain spaces
            elif rows:
                rows[-1][1] += ''.join(line.split())
    elif lines:
        header = lines[0].split()
        if len(header) == 2 and all(h.isdigit() for h in header):
            for line in lines[1:]:
                fields = line.split()
                if fields:
                    rows.append([fields[0], ''.join(fields[1:])])
    rows = [(_norm(n), s) for n, s in rows if n and s]
    if len(rows) < 2 or len({len(s) for _, s in rows}) != 1 or len({n for n, _ in rows}) != len(rows):
        return None
    return rows


def _read_table(path):
    lines = Path(path).read_text().splitlines()
    if not lines:
        return [], []
    header = lines[0].split('\t')
    keys = [h.lstrip('#') for h in header]
    rows = []
    for line in lines[1:]:
        if line.strip():
            fields = line.split('\t')
            rows.append(dict(zip(keys, fields + ['NA'] * (len(keys) - len(fields)))))
    return header, rows


class Resolver:
    """Locate retained alignments and map short IDs to full taxonomy labels."""

    def __init__(self, workpath, finalpath=None):
        self.workpath = Path(workpath)
        self.roots = list(dict.fromkeys([self.workpath, Path(finalpath or workpath)]))
        self.queries = {}
        for root in self.roots:
            qid = root / 'Query_sequences_id.txt'
            if qid.is_file():
                with qid.open(errors='replace') as stream:
                    for line in stream:
                        fields = line.rstrip('\n').split('\t')
                        if len(fields) >= 2 and not fields[0].startswith('#'):
                            self.queries.setdefault(fields[1], fields)
                            self.queries.setdefault(fields[0], fields)
        self.aliases = {}

    def species_roots(self, fields):
        roots = list(self.roots)
        if len(fields) >= 4 and fields[3] not in ('', 'NA', 'N/A'):
            stems = []
            try:
                if __package__:
                    from .caller_steps import fl_path_to_stem_map
                else:
                    from caller_steps import fl_path_to_stem_map
                paths = list(dict.fromkeys(f[3] for f in self.queries.values() if len(f) >= 4))
                mapped = fl_path_to_stem_map(paths).get(fields[3])
                if mapped:
                    stems.append(mapped)
            except Exception:
                pass
            stems.append(Path(fields[3]).stem)
            for stem in dict.fromkeys(stems):
                sp = self.workpath / (stem + '_dir')
                if sp.is_dir() and sp not in roots:
                    roots.append(sp)
        return roots

    def alignment(self, gene, shortname):
        fields = self.queries.get(gene, [])
        nid = fields[0] if fields else ''
        names = [n for n in dict.fromkeys([nid, gene]) if n]
        shorts = [n for n in dict.fromkeys([shortname, fields[2] if len(fields) > 2 else '', nid]) if n and n != 'NA']
        roots = self.species_roots(fields)
        for root in roots:
            for sub in ('filesdir', '_run'):
                for name in names:
                    path = root / sub / (name + '.phy.txt')
                    if path.is_file():
                        rows = parse_alignment(path.read_text(errors='replace'))
                        if rows:
                            return rows, str(path), nid
        for root in reversed(roots):
            for name in shorts:
                path = root / 'alignmentdir' / (name + '.fas')
                if path.is_file():
                    rows = parse_alignment(path.read_text(errors='replace'))
                    if rows:
                        return rows, str(path), nid
            archive = root / 'alignmentdir.tar.gz'
            if archive.is_file():
                try:
                    with tarfile.open(archive, 'r:gz') as tar:
                        for name in shorts:
                            try:
                                member = tar.getmember('alignmentdir/' + name + '.fas')
                            except KeyError:
                                continue
                            stream = tar.extractfile(member)
                            if stream is None:
                                continue
                            rows = parse_alignment(stream.read().decode(errors='replace'))
                            if rows:
                                return rows, '%s::%s' % (archive, member.name), nid
                except (OSError, tarfile.TarError):
                    pass
        return None, 'NA', nid

    def load_aliases(self, wanted):
        need = {w for w in wanted if w not in self.aliases and w not in self.queries}
        for root in self.roots:
            if not need:
                break
            for name in ('Query_sequences_id.txt', 'Database_sequences_id.txt'):
                path = root / name
                if not need or not path.is_file():
                    continue
                with path.open(errors='replace') as stream:
                    for line in stream:
                        fields = line.rstrip('\n').split('\t')
                        if len(fields) >= 2 and fields[0] in need:
                            self.aliases[fields[0]] = fields[1]
                            need.discard(fields[0])
                            if not need:
                                break

    def full(self, name):
        if name in self.aliases:
            return self.aliases[name]
        fields = self.queries.get(name)
        if fields and fields[0] == name:
            return fields[1]
        return name


def _strip_prefix(label):
    """Collated multi-species archives drop the synthetic `A044_` / `s01__` protein prefix."""
    return re.sub(r'\.(?:s\d+__|[A-Za-z]+\d+_)', '.', label)


def build_constraint(rows, resolver, gene, nid):
    """Return (constraint dict) or a SKIPPED status string."""
    if len(rows) < 4:
        return 'SKIPPED_TOO_FEW_SEQUENCES'
    labels = [(name, resolver.full(name)) for name, _ in rows]
    query = [name for name, full in labels if name in (nid, gene) or full == gene]
    if not query:
        query = [name for name, full in labels if _strip_prefix(full) == _strip_prefix(gene)]
    if len(query) != 1:
        return 'SKIPPED_QUERY_NOT_IN_ALIGNMENT'
    q_clade = canonical_clade_for_leaf(gene) or canonical_clade_for_leaf(resolver.full(query[0]))
    if not q_clade:
        return 'SKIPPED_NO_INGROUP_CONSTRAINT'
    ingroup = [name for name, full in labels if name != query[0] and canonical_clade_for_leaf(full) == q_clade]
    if not ingroup:
        return 'SKIPPED_NO_INGROUP_CONSTRAINT'
    outgroup = [name for name, _ in rows if name != query[0] and name not in ingroup]
    if len(outgroup) < 2:
        return 'SKIPPED_TRIVIAL_CONSTRAINT'
    return {'query': query[0], 'ingroup': ingroup, 'outgroup': outgroup}


def parse_iqtree_user_trees(path):
    """Return {tree_index: {'logL', 'deltaL', 'p_AU'}} from an IQ-TREE .iqtree report."""
    text = Path(path).read_text(errors='replace')
    start = text.find('USER TREES')
    if start < 0:
        return {}
    out = {}
    for line in text[start:].splitlines():
        tokens = line.split()
        if not tokens or not tokens[0].isdigit():
            if out and not line.strip():
                break
            continue
        nums = []
        for token in tokens:
            try:
                nums.append(float(token))
            except ValueError:
                pass
        if len(nums) >= 8:
            out[int(nums[0])] = {'logL': nums[1], 'deltaL': nums[2], 'p_AU': nums[7]}
    return out


def _run(cmd, cwd):
    return subprocess.run(cmd, cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)


def run_one(rows, constraint, iqtree, replicates, alpha, workroot, keep=False):
    tmp = Path(tempfile.mkdtemp(prefix='au-', dir=workroot))
    try:
        mapping = {name: 's%05d' % i for i, (name, _) in enumerate(rows, 1)}
        with open(tmp / 'aln.fasta', 'w') as out:
            for name, seq in rows:
                out.write('>%s\n%s\n' % (mapping[name], seq))
        inside = [mapping[constraint['query']]] + [mapping[n] for n in constraint['ingroup']]
        outside = [mapping[n] for n in constraint['outgroup']]
        (tmp / 'h0.constraint.nwk').write_text('((%s),(%s));\n' % (','.join(inside), ','.join(outside)))
        common = ['-s', 'aln.fasta', '-m', MODEL, '-nt', '1', '-seed', '12345', '-quiet', '-redo']
        for prefix, extra in (('ml', ['-fast']), ('h0', ['-fast', '-g', 'h0.constraint.nwk'])):
            r = _run([iqtree] + common + ['-pre', prefix] + extra, tmp)
            if r.returncode != 0 or not (tmp / (prefix + '.treefile')).is_file():
                return {'status': 'FAILED_IQTREE', 'detail': '%s: %s' % (prefix, (r.stderr or '')[-300:].strip())}
        (tmp / 'trees.nwk').write_text((tmp / 'ml.treefile').read_text().strip() + '\n' +
                                       (tmp / 'h0.treefile').read_text().strip() + '\n')
        r = _run([iqtree] + common + ['-pre', 'au', '-z', 'trees.nwk', '-zb', str(replicates), '-au', '-n', '0'], tmp)
        table = parse_iqtree_user_trees(tmp / 'au.iqtree') if (tmp / 'au.iqtree').is_file() else {}
        if r.returncode != 0 or 1 not in table or 2 not in table:
            return {'status': 'FAILED_IQTREE', 'detail': 'au: %s' % (r.stderr or '')[-300:].strip()}
        ml, h0 = table[1], table[2]
        return {'status': 'OK', 'lnL_ML': ml['logL'], 'lnL_H0': h0['logL'], 'deltaL': h0['deltaL'],
                'p_AU': h0['p_AU'], 'reject': 'yes' if h0['p_AU'] < alpha else 'no', 'detail': '.'}
    finally:
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)


def _fmt(value):
    if value is None:
        return 'NA'
    if isinstance(value, float):
        return '%.6g' % value
    return str(value)


def run_au_tests(workpath, finalpath=None, table=None, replicates=10000, threads=1, alpha=0.05,
                 iqtree=None, keep=False):
    workpath = Path(workpath)
    table = Path(table) if table else Path(finalpath or workpath) / 'HGT_final_info.txt'
    if not table.is_file():
        print('[au-test] SKIP: %s missing' % table)
        return {}
    header, events = _read_table(table)
    resolver = Resolver(workpath, finalpath)
    prepared = []
    for event in events:
        gene, short = event.get('GeneName', ''), event.get('Shortname', '')
        rows, source, nid = resolver.alignment(gene, short)
        prepared.append([event, gene, short, rows, source, nid])
    resolver.load_aliases({name for item in prepared if item[3] for name, _ in item[3]})
    workroot = Path(finalpath or workpath) / '.au_test'
    workroot.mkdir(exist_ok=True)

    def job(item):
        event, gene, short, rows, source, nid = item
        base = {'GeneName': gene, 'Shortname': short, 'Alignment': source, 'Replicates': replicates,
                'Alpha': alpha, 'Model': MODEL}
        if not rows:
            return dict(base, status='SKIPPED_NO_ALIGNMENT', detail='no retained per-query alignment')
        constraint = build_constraint(rows, resolver, gene, nid)
        base.update(Sequences=len(rows))
        if isinstance(constraint, str):
            return dict(base, status=constraint, detail='.')
        base.update(IngroupWithQuery=1 + len(constraint['ingroup']), Outgroup=len(constraint['outgroup']))
        if not iqtree:
            return dict(base, status='SKIPPED_IQTREE_MISSING', detail='bundled iqtree unavailable')
        return dict(base, **run_one(rows, constraint, iqtree, replicates, alpha, workroot, keep))

    workers = max(1, int(threads or 1))
    if workers > 1 and len(prepared) > 1:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(job, prepared))
    else:
        results = [job(item) for item in prepared]
    if not keep:
        shutil.rmtree(workroot, ignore_errors=True)

    by_gene = {}
    summary_path = Path(finalpath or workpath) / SUMMARY
    with open(summary_path, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=SUMMARY_COLUMNS, delimiter='\t')
        writer.writeheader()
        for res in results:
            row = {
                'GeneName': res['GeneName'], 'Shortname': res['Shortname'], 'AU_Test_Status': res['status'],
                'AU_Delta_lnL': _fmt(res.get('deltaL')), 'AU_p_Value': _fmt(res.get('p_AU')),
                'AU_Reject_Vertical_H0': res.get('reject', 'NA'), 'lnL_ML': _fmt(res.get('lnL_ML')),
                'lnL_H0': _fmt(res.get('lnL_H0')), 'Sequences': _fmt(res.get('Sequences')),
                'IngroupWithQuery': _fmt(res.get('IngroupWithQuery')), 'Outgroup': _fmt(res.get('Outgroup')),
                'Replicates': res['Replicates'], 'Alpha': res['Alpha'], 'Model': res['Model'],
                'Alignment': res['Alignment'], 'Detail': (res.get('detail') or '.').replace('\t', ' ').replace('\n', ' ')}
            writer.writerow(row)
            by_gene[res['GeneName']] = row

    lines = table.read_text().splitlines()
    out_header = list(header)
    keys = [h.lstrip('#') for h in out_header]
    idx = {}
    for col in FINAL_COLUMNS:
        if col in keys:
            idx[col] = keys.index(col)
        else:
            out_header.append(col)
            keys.append(col)
            idx[col] = len(keys) - 1
    out = ['\t'.join(out_header)]
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = line.split('\t')
        while len(fields) < len(keys):
            fields.append('NA')
        row = by_gene.get(fields[0], {})
        for col in FINAL_COLUMNS:
            fields[idx[col]] = row.get(col, 'NA')
        out.append('\t'.join(fields))
    tmp = table.with_name('.' + table.name + '.au.%d' % os.getpid())
    tmp.write_text('\n'.join(out) + '\n')
    os.replace(tmp, table)
    counts = {}
    for res in results:
        counts[res['status']] = counts.get(res['status'], 0) + 1
    print('[au-test] %d row(s): %s -> %s' % (len(results), counts, summary_path))
    return by_gene


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('-pp', '--primarypath', required=True)
    p.add_argument('-fp', '--finalpath', default=None)
    p.add_argument('-table', '--table', default=None)
    p.add_argument('--replicates', type=_positive_int, default=10000)
    p.add_argument('--threads', type=_positive_int, default=1)
    p.add_argument('--alpha', type=float, default=0.05)
    p.add_argument('-iqtree', '--iqtree', default=None, help='bundled iqtree path (default: vendor iqtree)')
    p.add_argument('--keep', action='store_true', default=False)
    args = p.parse_args(argv)
    iqtree = args.iqtree
    if not iqtree:
        try:
            if __package__:
                from .vendor_tools import find_tool
            else:
                from vendor_tools import find_tool
            iqtree = find_tool('iqtree', root=Path(__file__).resolve().parents[1])
        except (FileNotFoundError, OSError) as exc:
            print('[au-test] WARN: %s' % exc, file=sys.stderr)
            iqtree = None
    run_au_tests(args.primarypath, args.finalpath, args.table, args.replicates, args.threads,
                 args.alpha, iqtree, args.keep)
    return 0


if __name__ == '__main__':
    sys.exit(main())
