"""Project subgroup representative outputs with explicit provenance.

The pipeline builds one tree/search per subgroup, not an independent analysis
for every member. A projected member must nevertheless be present under its own
query ID for downstream inference. Only query labels change; sequences, scores,
topology and branch lengths remain the representative's evidence.
"""
import hashlib
import os
from pathlib import Path
import re
import tempfile


def leaf_spans(text):
    """Yield exact Newick tip label spans, skipping comments and internal labels."""
    i, want = 0, True
    while i < len(text):
        c = text[i]
        if c.isspace():
            i += 1
            continue
        if c == '[':
            depth = 1
            i += 1
            while i < len(text) and depth:
                depth += (text[i] == '[') - (text[i] == ']')
                i += 1
            if depth:
                raise ValueError('Unterminated Newick comment')
            continue
        if c in '(,':
            want = True
            i += 1
            continue
        if c in '):;':
            want = False
            i += 1
            continue
        start = i
        if c == "'":
            label = []
            i += 1
            while i < len(text):
                if text[i] == "'":
                    if i + 1 < len(text) and text[i + 1] == "'":
                        label.append("'")
                        i += 2
                        continue
                    i += 1
                    break
                label.append(text[i])
                i += 1
            else:
                raise ValueError('Unterminated Newick label')
            label = ''.join(label)
        else:
            while i < len(text) and not text[i].isspace() and text[i] not in '(),:;[]':
                i += 1
            label = text[start:i]
        if want:
            yield start, i, label
        want = False


def quote_label(label):
    return "'" + label.replace("'", "''") + "'" if re.search(r"[\s\(\)\[\],:;'\"]", label) else label


def _query_id_tail(label):
    """Extract `.orig_id@@taxid` suffix from `Kingdom--Phylum--Species.orig_id@@taxid`."""
    if not label or '@@' not in label:
        return None
    head, tid = label.rsplit('@@', 1)
    if not tid.isdigit() or '--' not in head:
        return None
    parts = head.split('--', 2)
    if len(parts) < 3 or '.' not in parts[2]:
        return None
    _, orig_id = parts[2].split('.', 1)
    if not orig_id:
        return None
    return '.%s@@%s' % (orig_id, tid)


def tree(text, representative, member):
    spans = list(leaf_spans(text))
    present = [s for s in spans if s[2] == member]
    if len(present) == 1:
        return text
    if present:
        raise ValueError('Duplicate member query tip: ' + member)
    old = [s for s in spans if s[2] == representative]
    if len(old) != 1:
        rep_tail = _query_id_tail(representative)
        if rep_tail:
            tail_hits = [s for s in spans if _query_id_tail(s[2]) == rep_tail]
            if len(tail_hits) == 1:
                old = tail_hits
    if len(old) != 1:
        raise ValueError('Expected exactly one representative tip: ' + representative)
    start, end, _ = old[0]
    return text[:start] + quote_label(member) + text[end:]


def alignment(text, representative, member):
    lines = text.splitlines(keepends=True)
    def norm(nid):
        return nid.replace('--', '@@')
    rows = [(i, re.match(r'(\s*)(\S+)(\s+)(.*)', line)) for i, line in enumerate(lines[1:], 1)]
    rows = [(i, match) for i, match in rows if match]
    present = [(i, m) for i, m in rows if norm(m[2]) == member]
    if len(present) == 1:
        return text
    old = [(i, m) for i, m in rows if norm(m[2]) == representative]
    if present or len(old) != 1:
        raise ValueError('Ambiguous/missing query in representative alignment')
    i, m = old[0]
    label = member.replace('@@', '--') if '--' in m[2] else member
    lines[i] = lines[i][:m.start(2)] + label + lines[i][m.end(2):]
    return ''.join(lines)


def blast(text, representative, member):
    # The search evidence is inherited. Do not alter subjects, scores or HSPs.
    return re.sub(r'^(Query=\s+)' + re.escape(representative) + r'(?=\s|$)',
                  lambda m: m[1] + member, text, flags=re.MULTILINE)


def joint_clade(tree, tips):
    """Require an edge separating all observed query tips from all references."""
    wanted = set(tips)
    external = {t.name for t in tree.get_terminals()} - wanted
    if len(wanted) < 2 or len(external) < 2:
        return False
    return any({t.name for t in branch.get_terminals()} in (wanted, external)
               for branch in tree.get_nonterminals())


def joint_views(treefile, phy, names, surviving, member_labels):
    """Fit once. Derive focal views so other query tips cannot count as donors."""
    from Bio import Phylo
    from io import StringIO
    from tree_labels import render_unique
    treefile = Path(treefile)
    raw = treefile.read_text()
    rendered, _ = render_unique(raw, names, protected=surviving, reserved_labels=member_labels)
    treefile.write_text(rendered.rstrip() + '\n')
    has_clade = joint_clade(Phylo.read(StringIO(raw), 'newick'), surviving)
    lines = Path(phy).read_text().splitlines(keepends=True)
    for nid in surviving:
        others = set(surviving) - {nid}
        focal = Phylo.read(StringIO(raw), 'newick')
        for tip in sorted(others):
            focal.prune(tip)
        out = StringIO()
        Phylo.write(focal, out, 'newick', format_branch_length='%.15g', format_confidence='%.15g')
        view, _ = render_unique(out.getvalue(), names, nid, reserved_labels=member_labels)
        (treefile.parent / ('focal-' + nid + '.nwk')).write_text(view)
        rows = [line for line in lines[1:] if line.strip()
                and line.split()[0].replace('--', '@@') not in others]
        width = lines[0].split()[1]
        (treefile.parent / ('focal-' + nid + '.phy.txt')).write_text(
            '%d %s\n' % (len(rows), width) + ''.join(rows))
    return has_clade


def content(path, representative, member, names):
    path = Path(path)
    text = path.read_text()
    if path.name.endswith(('.treefile', '.nwk')):
        return tree(text, names.get(representative, representative), names.get(member, member))
    if path.name.endswith('.phy.txt'):
        return alignment(text, representative, member)
    return blast(text, representative, member)


def sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def publish(destination, text):
    destination = Path(destination)
    fd, temporary = tempfile.mkstemp(prefix='.member-output-', dir=destination.parent)
    try:
        with os.fdopen(fd, 'w') as stream:
            stream.write(text)
        os.replace(temporary, destination)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
