#!/usr/bin/env python3
"""Apply HGTstart's custom taxonomy edits to an NCBI taxdump (idempotent).

NCBI taxonomy has no Chromalveolate kingdom and keeps the three Archaeplastida
phyla directly under Eukaryota. HGTstart needs both grouping nodes, because the
donor/receptor kingdom of an HGT event is resolved against this tree.

Editing nodes.dmp by hand does NOT work: a hand-added line placed earlier in the
file is silently overridden by the original NCBI line further down (every reader
keeps the last occurrence of a taxid). This script instead rewrites the file so
each taxid appears exactly once with the intended parent, and it is idempotent:
running it on an already-patched taxdump reports 0 changes.

usage:
    patch_taxdump.py --taxdump <dir> --inplace          # backup then rewrite
    patch_taxdump.py --taxdump <dir> --outdir <dir>     # write a patched copy
    patch_taxdump.py --taxdump <dir> --dry-run          # report only
"""
import argparse
import hashlib
import os
import shutil
import subprocess
import sys
from datetime import datetime

# taxid, parent, rank, scientific name -- grouping nodes HGTstart needs
CUSTOM_TAXA = [
    ('233', '2759', 'kingdom', 'Chromalveolate'),
    ('243', '2759', 'clade', 'Archaeplastida'),
]

# taxid -> new parent (child taxa moved under the grouping nodes above)
REPARENT = {
    '3027': '233',        # Cryptophyceae
    '2608109': '233',     # Haptista
    '2698737': '233',     # Sar
    '33090': '243',       # Viridiplantae
    '38254': '243',       # Glaucophyta (Glaucocystophyceae)
    '2763': '243',        # Rhodophyta
}

SEP = '\t|\t'
EOL = '\t|\n'

# nodes.dmp column template used when a custom taxon line has to be rebuilt.
# Hand-edited lines are often space-padded / truncated, so they are not patched
# in place but rewritten as a well-formed 13-column row.
NODE_TAIL = ['', '0', '0', '11', '1', '0', '1', '1', '0', '']


def node_row(taxid, parent, rank):
    return SEP.join([taxid, parent, rank] + NODE_TAIL) + EOL


def split_row(line):
    return line.rstrip('\n').rstrip('\t|').split(SEP)


def patch_nodes(src, dst, report):
    """Rewrite nodes.dmp: reparent the listed taxa, keep one line per taxid."""
    custom = {t: (pa, rk) for t, pa, rk, _ in CUSTOM_TAXA}
    written = set()
    with open(src) as fin, open(dst, 'w') as fout:
        for line in fin:
            cols = split_row(line)
            if len(cols) < 3:
                fout.write(line)
                continue
            taxid, parent, rank = cols[0].strip(), cols[1].strip(), cols[2].strip()

            if taxid in custom:
                want_pa, want_rk = custom[taxid]
                if taxid in written:
                    report.append(('nodes.drop_dup', taxid, parent))
                    continue
                if parent != want_pa or rank != want_rk:
                    report.append(('nodes.fix_custom', taxid, 'parent=%s rank=%s (row rebuilt)'
                                   % (want_pa, want_rk)))
                    line = node_row(taxid, want_pa, want_rk)
                written.add(taxid)
                fout.write(line)
                continue

            if taxid in REPARENT:
                want_pa = REPARENT[taxid]
                if taxid in written:
                    report.append(('nodes.drop_dup', taxid, parent))
                    continue
                if parent != want_pa:
                    report.append(('nodes.reparent', taxid, '%s -> %s' % (parent, want_pa)))
                    cols[1] = want_pa
                    line = SEP.join(cols) + EOL
                written.add(taxid)
                fout.write(line)
                continue

            fout.write(line)

        for taxid, parent, rank, _name in CUSTOM_TAXA:
            if taxid not in written:
                report.append(('nodes.add', taxid, 'parent=%s rank=%s' % (parent, rank)))
                fout.write(node_row(taxid, parent, rank))


def patch_names(src, dst, report):
    """Rewrite names.dmp: make sure every custom taxon has its scientific name."""
    want = {t: nm for t, _pa, _rk, nm in CUSTOM_TAXA}
    seen = set()
    with open(src) as fin, open(dst, 'w') as fout:
        for line in fin:
            cols = split_row(line)
            if len(cols) >= 4:
                taxid, name, cls = cols[0].strip(), cols[1].strip(), cols[3].strip()
                if taxid in want and cls == 'scientific name':
                    if taxid in seen:
                        report.append(('names.drop_dup', taxid, name))
                        continue
                    if name != want[taxid]:
                        report.append(('names.rename', taxid, '%s -> %s' % (name, want[taxid])))
                        cols[1] = want[taxid]
                        line = SEP.join(cols) + EOL
                    seen.add(taxid)
            fout.write(line)
        for taxid, nm in want.items():
            if taxid not in seen:
                report.append(('names.add', taxid, nm))
                fout.write(SEP.join([taxid, nm, '', 'scientific name']) + EOL)


def verify(nodes_path):
    """Read back: every touched taxid must appear once with the intended parent."""
    want = dict(REPARENT)
    want.update({t: pa for t, pa, _rk, _nm in CUSTOM_TAXA})
    found = {}
    with open(nodes_path) as f:
        for line in f:
            cols = split_row(line)
            if len(cols) < 2:
                continue
            t = cols[0].strip()
            if t in want:
                found.setdefault(t, []).append(cols[1].strip())
    ok = True
    for t, pa in sorted(want.items()):
        got = found.get(t, [])
        flag = 'OK ' if got == [pa] else 'BAD'
        if got != [pa]:
            ok = False
        print('    %s taxid %-8s parent(s)=%s expected=%s' % (flag, t, got, pa))
    return ok


def md5_file(path):
    """md5 hex digest of a file (streamed so the ~204MB nodes.dmp is fine)."""
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def ensure_taxdump_patched(db_path):
    """Ensure the taxdump under db_path carries HGTstart's custom taxonomy edits.

    Mandatory pre-run guard shared by the hgtstart dispatcher and the standalone
    acrossgenomes block. Locates the taxdump at <db>/routinedatabase/taxdump/
    (old layout falls back to <db>/taxdump/), then patches nodes.dmp + names.dmp
    in place iff the on-disk nodes.dmp md5 differs from the md5 recorded in the
    guard log (.hgtstart_patched.md5). A md5 fingerprint -- not file existence --
    is the signal, so swapping in a fresh NCBI taxdump is detected even when the
    stale log remains. Any failure raises SystemExit (a wrong taxonomy must never
    silently proceed). Returns the taxdump directory.
    """
    rd = os.path.join(db_path, 'routinedatabase')
    rd = rd if os.path.isdir(rd) else db_path
    taxdump = os.path.join(rd, 'taxdump')
    nodes = os.path.join(taxdump, 'nodes.dmp')
    names = os.path.join(taxdump, 'names.dmp')
    if not (os.path.isfile(nodes) and os.path.isfile(names)):
        return taxdump

    log = os.path.join(taxdump, '.hgtstart_patched.md5')
    if os.path.isfile(log):
        try:
            with open(log) as f:
                first = f.read().strip().splitlines()
            if first and first[0].split('\t')[0] == md5_file(nodes):
                return taxdump  # already patched (md5 matches)
        except OSError:
            pass

    r = subprocess.run([sys.executable, os.path.abspath(__file__),
                        '--taxdump', taxdump, '--inplace'],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit('[ERR] taxdump patch failed (exit %d) for %s:\n%s'
                         % (r.returncode, taxdump, (r.stderr or r.stdout).strip()))

    with open(log, 'w') as f:
        f.write('%s\t%s\n' % (md5_file(nodes), datetime.now().strftime('%Y-%m-%d %H:%M:%S')))
    print('[taxdump] patched %s, guard log -> %s' % (taxdump, log))
    return taxdump


def main():
    ap = argparse.ArgumentParser(description='apply HGTstart custom taxonomy edits to a taxdump')
    ap.add_argument('--taxdump', required=True, help='taxdump directory (nodes.dmp + names.dmp)')
    ap.add_argument('--outdir', help='write the patched copy here (default: in place)')
    ap.add_argument('--inplace', action='store_true', help='rewrite the taxdump in place (backup first)')
    ap.add_argument('--dry-run', action='store_true', help='report the changes, write nothing')
    args = ap.parse_args()

    nodes = os.path.join(args.taxdump, 'nodes.dmp')
    names = os.path.join(args.taxdump, 'names.dmp')
    for p in (nodes, names):
        if not os.path.isfile(p):
            raise SystemExit('[ERR] missing %s' % p)
    if not args.outdir and not args.inplace and not args.dry_run:
        raise SystemExit('[ERR] choose --inplace, --outdir DIR or --dry-run')

    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    work = args.outdir or (args.taxdump + '.patch_tmp_' + stamp)
    os.makedirs(work, exist_ok=True)
    out_nodes = os.path.join(work, 'nodes.dmp')
    out_names = os.path.join(work, 'names.dmp')

    report = []
    print('[1/3] nodes.dmp')
    patch_nodes(nodes, out_nodes, report)
    print('[2/3] names.dmp')
    patch_names(names, out_names, report)

    print('[3/3] changes: %d' % len(report))
    kinds = {}
    for kind, taxid, detail in report:
        kinds[kind] = kinds.get(kind, 0) + 1
        print('    %-18s taxid %-8s %s' % (kind, taxid, detail))
    if not report:
        print('    none -- this taxdump already carries the custom edits (idempotent)')

    print('  verify (patched nodes.dmp):')
    if not verify(out_nodes):
        raise SystemExit('[ERR] verification failed, nothing was moved into place')

    if args.dry_run:
        shutil.rmtree(work, ignore_errors=True)
        print('[DRY-RUN] no file written')
        return

    if args.outdir:
        for extra in os.listdir(args.taxdump):
            if extra in ('nodes.dmp', 'names.dmp'):
                continue
            src = os.path.join(args.taxdump, extra)
            dst = os.path.join(args.outdir, extra)
            if not os.path.exists(dst) and os.path.isfile(src):
                os.symlink(os.path.abspath(src), dst)
        print('[OK] patched copy -> %s (other dmp files symlinked)' % args.outdir)
        return

    for live, new in ((nodes, out_nodes), (names, out_names)):
        bak = '%s.bak.%s' % (live, stamp)
        shutil.copy2(live, bak)
        shutil.copystat(live, new)
        os.replace(new, live)
        print('[OK] %s rewritten (backup: %s)' % (live, os.path.basename(bak)))
    shutil.rmtree(work, ignore_errors=True)


if __name__ == '__main__':
    main()
