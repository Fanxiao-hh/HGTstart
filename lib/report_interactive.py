"""English, offline, lazy report presentation; reads final results only.

No HGT inference, searches, rooting or date estimation occurs in this module.
"""
import argparse
import csv
import hashlib
import html
import json
import os
import re
import tarfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit, urlunsplit

ASSETS = Path(__file__).resolve().parent / 'report_assets'
TERM_COLUMNS = ['EGGNOGTerm', 'GOTerm', 'KEGGTerm', 'InterproscanTerm',
                'PANTHERTerm', 'SuperFamilyTerm', 'PfamTerm', 'KO']
FLANK_CLASSES = [
    ('1', '#b45c9d', 'Foreign-affiliated flanking gene'),
    ('2', '#4b8cbd', 'Native / Vertical flanking gene'),
    ('3', '#a2acb5', 'Scaffold boundary'),
    ('4', '#d66153', 'Focal HGT candidate'),
    ('5', '#68a874', 'Co-localized HGT / shared locus'),
    ('6', '#dbbc58', 'Unclassified / no-hit flanking gene'),
]
NA_SET = {None, '', '.', '-', 'NA', 'N/A', 'None'}
UPPER_ACRONYMS = {
    'DNA', 'RNA', 'ATP', 'ADP', 'AMP', 'GTP', 'GDP', 'GMP', 'CTP', 'UTP', 'UDP',
    'NAD', 'NADH', 'NADP', 'NADPH', 'FAD', 'FMN', 'ABC', 'GINS', 'PCI', 'HGT',
    'SAM', 'COA', 'P450', 'MAPK', 'TPR', 'WD40', 'LRR', 'PPR', 'MYB', 'WRKY',
    'NAC', 'BHLH', 'BZIP', 'SNARE', 'TRAP', 'SEC', 'SRP', 'ER', 'UV', 'FE', 'ZN',
}


def read_table(path):
    with path.open() as f:
        reader = csv.DictReader(f, delimiter='\t')
        fields = [x.lstrip('#') for x in reader.fieldnames]
        rows = [{k.lstrip('#'): v for k, v in r.items()} for r in reader]
    if any(None in r for r in rows):
        raise ValueError('Malformed final table')
    return fields, rows


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def relative_url(path, output):
    return quote(os.path.relpath(path, output.parent), safe='/@._-')


def find_flanks(workdir):
    for p in [workdir / 'compare/HGT_filtered__flanking_info',
              workdir / 'HGT_filtered__flanking_info',
              workdir / 'supplementary/tables/HGT_filtered__flanking_info']:
        if p.is_file():
            return p
    return None


def draw_flanks(path):
    if not path:
        return '<p>No flanking context table is available.</p>', {}
    fields, rows = read_table(path)
    positions = fields[1:]
    colour = {code: value for code, value, _ in FLANK_CLASSES}
    description = {code: value for code, _, value in FLANK_CLASSES}
    legend = '<div class="flank-legend">' + ''.join(
        '<span><i class="swatch" style="background:%s"></i>%s</span>' % (c, html.escape(label))
        for _, c, label in FLANK_CLASSES) + '</div>'
    width = max(900, 220 + len(positions) * 88)
    parts = ['<div class="flank-scroll"><svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Flanking gene context" viewBox="0 0 %s %s">' % (width, 70 + 32 * len(rows)),
             '<rect width="100%" height="100%" fill="white"/>']
    for j, pos in enumerate(positions):
        parts.append('<text x="%d" y="25" text-anchor="middle" font-size="12" fill="#516578">%s</text>' % (245 + j * 88, html.escape(pos)))
    counts = Counter()
    for i, row in enumerate(rows):
        y = 55 + i * 32
        parts.append('<text x="190" y="%s" text-anchor="end" font-family="Arial,sans-serif" font-size="12" fill="#314960">%s</text>' % (y + 4, html.escape(row[fields[0]])))
        parts.append('<line x1="222" x2="%s" y1="%s" y2="%s" stroke="#d1dce6"/>' % (245 + (len(positions) - 1) * 88 + 24, y, y))
        for j, pos in enumerate(positions):
            value = row[pos]
            m = re.fullmatch(r'([1-6])\((.*)\)', value)
            if not m:
                raise ValueError('Unknown flanking classification: ' + value)
            code, gene = m.groups()
            if pos == 'HGT' and code in ('4', '5'):
                code = '4'
            elif pos != 'HGT' and code in ('4', '5'):
                code = '5'
            counts[code] += 1
            title = '%s | %s | %s' % (pos, gene, description[code])
            parts.append('<rect class="flank-block" x="%s" y="%s" width="48" height="16" rx="5" fill="%s" stroke="#fff" tabindex="0" aria-label="%s"><title>%s</title></rect>' %
                         (221 + j * 88, y - 8, colour[code], html.escape(title, quote=True), html.escape(title)))
    parts.append('</svg></div>')
    note = ('Hover over a block for the gene ID, relative locus position and classification. '
            'Blocks show ordered coding loci along the scaffold rather than physical base-pair distances. '
            'Red marks the focal HGT candidate; green marks a co-localized HGT candidate sharing the genomic neighborhood; '
            'blue marks native/vertical host flanking genes.')
    return legend + ''.join(parts) + '<details class="figure-notes"><summary>How to read this diagram</summary><p>' + note + '</p></details>', dict(counts)


def relocate_links(fragment, origin, output):
    def replace(m):
        value = html.unescape(m.group(3)); u = urlsplit(value)
        if not u.path or u.scheme or u.netloc:
            return m.group(0)
        source = (origin.parent / unquote(u.path)).resolve()
        if not source.is_file():
            raise FileNotFoundError(source)
        url = urlunsplit(('', '', relative_url(source, output), u.query, u.fragment))
        return m.group(1) + m.group(2) + html.escape(url, quote=True) + m.group(2)
    return re.sub(r'''(\b(?:href|src|poster|data)\s*=\s*)(["'])(.*?)\2''', replace, fragment, flags=re.I | re.S)


def _smart_case_panther(desc):
    words = desc.strip().rstrip('.').split()
    if not words:
        return ''
    if not desc.isupper():
        return desc.strip().rstrip('.')
    out = []
    for idx, w in enumerate(words):
        clean = re.sub(r'[^A-Za-z0-9]', '', w)
        if clean in UPPER_ACRONYMS or (any(c.isdigit() for c in w) and len(w) <= 6):
            out.append(w)
        elif idx == 0:
            out.append(w.capitalize())
        else:
            out.append(w.lower())
    return ' '.join(out)


def _derive_term_description(row):
    panther = row.get('PANTHERTerm', 'NA')
    if panther not in NA_SET:
        for item in str(panther).split(';'):
            m = re.match(r'^(PTHR\S+)\s+(.+)$', item.strip())
            if m and m.group(2).strip() not in NA_SET and 'UNCHARACTERIZED' not in m.group(2).upper():
                return '%s [%s]' % (_smart_case_panther(m.group(2)), m.group(1)), 'PANTHER_family_annotation'
        m0 = re.match(r'^(PTHR\S+)\s+(.+)$', str(panther).split(';')[0].strip())
        if m0 and m0.group(2).strip() not in NA_SET:
            return '%s [%s]' % (_smart_case_panther(m0.group(2)), m0.group(1)), 'PANTHER_family_annotation'

    ipr = row.get('InterproscanTerm', 'NA')
    if ipr not in NA_SET:
        for item in str(ipr).split(';'):
            m = re.match(r'^(IPR\d+)\s+(.+)$', item.strip())
            if m and m.group(2).strip(' .') not in NA_SET:
                return '%s [%s]' % (m.group(2).strip(' .').replace('_', ' '), m.group(1)), 'InterPro_domain_annotation'

    pfam = row.get('PfamTerm', 'NA')
    if pfam not in NA_SET:
        first = str(pfam).split(';')[0].strip()
        m = re.match(r'^(PF\d+)\s+(.+)$', first)
        if m and m.group(2).strip(' .') not in NA_SET:
            return '%s domain-containing protein [%s]' % (m.group(2).strip(' .'), m.group(1)), 'Pfam_domain_annotation'

    sup = row.get('SuperFamilyTerm', 'NA')
    if sup not in NA_SET:
        first = str(sup).split(';')[0].strip()
        m = re.match(r'^(SSF\d+)\s+(.+)$', first)
        if m and m.group(2).strip(' .') not in NA_SET:
            return '%s superfamily protein [%s]' % (m.group(2).strip(' .'), m.group(1)), 'SUPERFAMILY_annotation'

    go = row.get('GOTerm', 'NA')
    if go not in NA_SET:
        for item in str(go).split(';'):
            m = re.match(r'^(GO:\d+)\s+(?:[FPC]:)?(.+)$', item.strip())
            if m and m.group(2).strip() not in NA_SET:
                return '%s [%s]' % (m.group(2).strip(), m.group(1)), 'GO_annotation'

    egg = row.get('EGGNOGTerm', 'NA')
    if egg not in NA_SET:
        first = str(egg).split(';')[0].strip().rstrip('.')
        if first not in NA_SET:
            return 'Orthologous group %s' % first, 'eggNOG_annotation'

    return 'Uncharacterized candidate protein', 'unannotated'


def _load_sidecar_annotations(workdir):
    meta_by_gene = {}
    for mp in [workdir / 'reportdir/gene_metadata.json', workdir / 'functional_annotation/metadata_evidence.json']:
        if mp.is_file():
            try:
                raw = json.loads(mp.read_text())
                if isinstance(raw, dict) and 'genes' in raw:
                    meta_by_gene.update(raw['genes'])
                elif isinstance(raw, dict) and 'rows' in raw:
                    for item in raw['rows']:
                        g = item.get('gene', '')
                        ann = item.get('annotation') or {}
                        if g:
                            meta_by_gene.setdefault(g, {}).update(ann)
            except (OSError, ValueError):
                pass

    sp_by_query = {}
    for ap in [
        workdir / 'compare/functional_enrichment/annotation/annotation_report.json',
        workdir / 'Functional_enrichment/annotation/annotation_report.json',
    ]:
        if ap.is_file():
            try:
                ar = json.loads(ap.read_text())
                for rec in ar.get('records', []):
                    q = rec.get('query', '')
                    if q:
                        sp_by_query[q] = rec
                        stripped = re.sub(r'^(?:s\d+__|[A-Za-z]+\d+_)', '', q)
                        if stripped and stripped != q:
                            sp_by_query.setdefault(stripped, rec)
                break
            except (OSError, ValueError):
                pass
    return meta_by_gene, sp_by_query


def _load_archive_trees(workdir):
    """Read fallback Newick trees from treedir/ or treedir.tar.gz if needed."""
    out = {}
    tdir = workdir / 'treedir'
    if tdir.is_dir():
        for tf in tdir.glob('*.treefile'):
            out[tf.name] = tf.read_text().strip()
            out[tf.name[:-9]] = out[tf.name]
        return out
    tarch = workdir / 'treedir.tar.gz'
    if tarch.is_file():
        try:
            with tarfile.open(tarch, 'r:gz') as tar:
                for member in tar.getmembers():
                    if member.isfile() and member.name.endswith('.treefile'):
                        base = os.path.basename(member.name)
                        with tar.extractfile(member) as fh:
                            txt = fh.read().decode('utf-8', errors='ignore').strip()
                        out[base] = txt
                        out[base[:-9]] = txt
        except (OSError, tarfile.TarError):
            pass
    return out


def render(workdir, old_report, output):
    workdir, old_report, output = Path(workdir).resolve(), Path(old_report).resolve(), Path(output).resolve()
    table = workdir / 'HGT_final_info.txt'
    table_hash = digest(table)
    fields, rows = read_table(table)
    if len({r['Shortname'] for r in rows}) != len(rows):
        raise ValueError('Duplicate short query IDs in final table')
    old_html = old_report.read_text()
    # Reuse only already-rendered comparative figures. Rebuild all per-gene views from the final table.
    retained = []
    for title, body in re.findall(r'<section[^>]*>\s*<h2[^>]*>(.*?)</h2>(.*?)</section>', old_html, flags=re.S):
        plain = re.sub('<[^>]+>', '', title)
        if re.match(r'[45678]\.', plain):
            retained.append('<section><h2>%s</h2>%s</section>' % (title, relocate_links(body, old_report, output)))

    meta_by_gene, sp_by_query = _load_sidecar_annotations(workdir)
    archive_trees = None

    trees, evidence_links, tree_sources = {}, {}, []
    for row in rows:
        gene = row['Shortname']
        gname = row.get('GeneName', '')
        saved_meta = meta_by_gene.get(gene) or meta_by_gene.get(gname) or {}

        # Restore direction/rooting details from DirectionEvidence JSON when slimmed out of disk table
        ev_json = {}
        ev_rel = row.get('DirectionEvidence', '')
        if ev_rel and ev_rel not in NA_SET:
            ev_p = (workdir / ev_rel).resolve()
            if ev_p.is_file():
                try:
                    ev_json = json.loads(ev_p.read_text())
                except (OSError, ValueError):
                    ev_json = {}
        for extra_k in ('RootStatus', 'RootScenarios', 'InformativeRoots', 'DirectionScore',
                        'DirectionStatus', 'DirectionPreference', 'RootedTree', 'RootAlternatives'):
            if row.get(extra_k) in NA_SET:
                val = saved_meta.get(extra_k) if saved_meta.get(extra_k) not in NA_SET else ev_json.get(extra_k)
                if val not in NA_SET:
                    row[extra_k] = str(val)
        for path_k in ('DirectionEvidence', 'RootedTree', 'RootAlternatives', 'DatingEvidence'):
            pval = row.get(path_k)
            if pval and pval not in NA_SET:
                cand_p = (workdir / str(pval)).resolve()
                if not cand_p.is_file():
                    alt_rel = 'reportdir/direction_evidence/' + os.path.basename(str(pval))
                    if (workdir / alt_rel).is_file():
                        row[path_k] = alt_rel
                    else:
                        row[path_k] = 'NA'
                elif str(pval).startswith('HGT_direction/'):
                    alt_rel = 'reportdir/direction_evidence/' + os.path.basename(str(pval))
                    if (workdir / alt_rel).is_file():
                        row[path_k] = alt_rel
        if row.get('RootStatus') in NA_SET:
            row['RootStatus'] = 'unrooted_or_unresolved'

        # Enrich Swiss-Prot status, accession, and display string
        sp_rec = sp_by_query.get(gene) or sp_by_query.get(gname)
        if sp_rec and sp_rec.get('hit'):
            hit = sp_rec['hit']
            acc = hit.get('accession', '')
            ident = hit.get('identity_pct')
            ev_num = hit.get('evalue')
            row['SwissProtStatus'] = 'mapped_hit'
            row['SwissProtAccession'] = acc
            if isinstance(ident, (int, float)) and isinstance(ev_num, (int, float)):
                row['SwissProtDisplay'] = '%s (%.0f%%, %.1e)' % (acc, ident, ev_num)
            else:
                row['SwissProtDisplay'] = acc
        elif any(row.get(tc) not in NA_SET for tc in ('InterproscanTerm', 'PANTHERTerm', 'SuperFamilyTerm', 'KEGGTerm', 'GOTerm')):
            row['SwissProtStatus'] = 'mapped_hit'
            row['SwissProtAccession'] = saved_meta.get('SwissProtAccession', 'NA')
            row['SwissProtDisplay'] = (saved_meta.get('SwissProtAccession')
                                       if saved_meta.get('SwissProtAccession') not in NA_SET else 'Homology mapped')
        else:
            row['SwissProtStatus'] = 'no_hit'
            row['SwissProtAccession'] = 'NA'
            row['SwissProtDisplay'] = '-'

        # Enrich Description cleanly without leaving blank/NA cells
        desc = row.get('Description')
        desc_src = row.get('DescriptionSource', 'NA')
        if desc in NA_SET:
            desc = saved_meta.get('Description')
            desc_src = saved_meta.get('DescriptionSource', desc_src)
        if desc in NA_SET and sp_rec and (sp_rec.get('hit') or {}).get('title') not in NA_SET:
            desc = sp_rec['hit']['title']
            desc_src = 'UniProtKB_SwissProt_top_hit'
        if desc in NA_SET:
            desc, desc_src = _derive_term_description(row)
        row['Description'] = desc
        if desc_src not in NA_SET:
            row['DescriptionSource'] = desc_src

        evidence_links[gene] = {}
        for key in ('DirectionEvidence', 'RootedTree', 'RootAlternatives', 'DatingEvidence'):
            value = row.get(key)
            if value and value not in NA_SET:
                p = (workdir / value).resolve()
                if p.is_file():
                    evidence_links[gene][key] = relative_url(p, output)
        rooted = row.get('RootedTree')
        path = (workdir / rooted).resolve() if rooted and rooted not in NA_SET else None
        if (path is None or not path.is_file()) and saved_meta.get('RootedTreeLocal'):
            cand_rt = (workdir / saved_meta['RootedTreeLocal']).resolve()
            if cand_rt.is_file():
                path = cand_rt
        alternatives = row.get('RootAlternatives')
        apath = (workdir / alternatives).resolve() if alternatives and alternatives not in NA_SET else None
        nwk_str = path.read_text().strip() if path and path.is_file() else ''
        if not nwk_str:
            if archive_trees is None:
                archive_trees = _load_archive_trees(workdir)
            ref_t = row.get('ReferenceTree', '')
            ref_base = ref_t.split('::')[-1].split('/')[-1] if ref_t not in NA_SET else ''
            nwk_str = archive_trees.get(ref_base) or archive_trees.get(gname) or archive_trees.get(gene) or ''
        trees[gene] = {
            'newick': nwk_str,
            'alternatives': [line.strip() for line in apath.read_text().splitlines() if line.strip()] if apath and apath.is_file() else [],
        }
        if path and path.is_file():
            tree_sources.append({'gene': gene, 'path': str(path), 'sha256': digest(path), 'root_status': row.get('RootStatus'),
                                 'alternative_count': len(trees[gene]['alternatives'])})
        for key in list(evidence_links[gene]):
            if key in fields:
                row[key] = evidence_links[gene][key]

    for extra_field in ('Description', 'RootStatus', 'SwissProtStatus', 'SwissProtAccession', 'SwissProtDisplay'):
        if extra_field not in fields:
            fields.append(extra_field)

    counts = {k: sum(r.get(k) not in NA_SET for r in rows) for k in TERM_COLUMNS}
    root_counts = dict(Counter(r.get('RootStatus', 'not_recorded') for r in rows))
    flank_path = find_flanks(workdir)
    flanks, flank_counts = draw_flanks(flank_path)
    if flank_path:
        flanks += '<div class="figure-downloads"><a class="flank-data-download" href="%s" download>Download diagram data (TSV)</a></div>' % relative_url(flank_path, output)
    data = {'rows': rows, 'fields': fields, 'trees': trees, 'evidenceLinks': evidence_links,
            'annotationCounts': counts, 'rootCounts': root_counts, 'tableSHA256': table_hash}
    payload = json.dumps(data, ensure_ascii=True, separators=(',', ':')).replace('<', '\\u003c').replace('>', '\\u003e').replace('&', '\\u0026')
    css = (ASSETS / 'report_ui.css').read_text()
    licences = (ASSETS / 'THIRD_PARTY_LICENSES.txt').read_text().replace('*/', '* /')
    js = ('/*\n' + licences + '\n*/\n' + (ASSETS / 'report_ui.bundle.js').read_text()).replace('</script', '<\\/script')
    flank_audit = next((p for p in [workdir / 'compare/flank_nohit_audit.tsv', workdir / 'Compare/flank_nohit_audit.tsv'] if p.is_file()), None)
    if flank_audit is not None:
        _, audit_rows = read_table(flank_audit)
        zero = [row for row in audit_rows if row.get('status') == 'verified_successful_zero_hit']
        unknown = [row for row in audit_rows if row.get('status') != 'verified_successful_zero_hit']
        note = ('Previously unclassified neighbours: %d proteins have verified successful zero-hit receipts; '
                '%d lack verified search evidence in the inspected outputs. Unverified searches are not confirmed zero hits. '
                'The new outward flank rule applies to future filtering. This report retains the previous candidate selection and neighbour coordinates.') % (len(zero), len(unknown))
        flanks += '<details class="figure-notes"><summary>Audit of previously unclassified neighbours</summary><p>' + html.escape(note) + '</p><a download href="' + relative_url(flank_audit, output) + '">Per-protein audit (TSV)</a></details>'

    raw_name = workdir.name.removesuffix('_dir')
    raw_name = re.sub(r'^[A-Za-z]+\d+_', '', raw_name)
    name = 'Zizipju' if any('Ziziphus_jujuba' in r.get('GeneName', '') for r in rows) else raw_name
    family_source = next((p for p in [
        workdir / 'reportdir/OGFamily_sources.tsv',
        workdir / 'compare/OGFamily_sources.tsv',
        workdir / 'family_evidence/OGFamily_sources.tsv',
    ] if p.is_file()), None)
    family_note = 'OGFamily uses the native HOG when available; otherwise it uses a uniquely assigned global EXF. EXF denotes a similarity family, not a proven ortholog group.'
    if family_source:
        family_note += ' <a href="%s">Family assignment evidence</a>' % relative_url(family_source, output)
    cards = [('Candidates', len(rows)), ('OGFamily assigned', sum(r.get('OGFamily') not in NA_SET for r in rows)),
             ('Swiss-Prot mapped', sum(r.get('SwissProtStatus') == 'mapped_hit' for r in rows)), ('GO annotated', counts['GOTerm']),
             ('eggNOG annotated', counts['EGGNOGTerm']), ('KEGG / KO annotated', max(counts['KEGGTerm'], counts['KO']))]
    stats = ''.join('<div class="stat"><strong>%s<span style="display:inline;font-size:13px"> / %s</span></strong><span>%s</span></div>' % (n, len(rows), label) for label, n in cards)
    timestamp = datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')
    body = '''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{name} | HGT results</title><style>{css}</style></head><body><main>
<header><div class="eyebrow">HGTstart · interactive results</div><h1>{name}</h1><p>Candidate evidence, functional annotation and interactive gene trees</p><p>Report build: {timestamp}</p></header>
<div class="stats">{stats}</div><p class="notice">These are candidates, not confirmed biological positives. Tree and detail panels are generated only when opened. The table below and every gene detail use the same final annotation table.</p>
<div class="overview-links"><a href="{table_url}" download>Download final table</a><a href="#summary">Candidate summary</a><a href="#flanking">Flanking context</a><a href="#metabolic-pathways">Metabolic pathways</a></div>
<section id="summary"><h2>1. HGT summary</h2><p class="muted">{family_note}</p><div class="toolbar"><input id="summary-search" type="search" aria-label="Search candidates" placeholder="Search gene, family or annotation..."><select id="annotation-filter" aria-label="Annotation filter"><option value="all">All annotations</option><option value="mapped">Swiss-Prot mapped</option><option value="missing">No Swiss-Prot hit</option></select><span id="row-count" class="muted"></span></div><p class="muted">Scroll horizontally for all columns and vertically for candidates. Click an annotation or Details to inspect its source. Descriptions and KO assignments retain source evidence. Direct gene mappings and Swiss-Prot homology transfers are distinguished in Details; unavailable assignments remain NA.</p><div class="scroll-table" tabindex="0" aria-label="Scrollable candidate summary"><table id="summary-table"><thead><tr id="summary-head"></tr></thead><tbody id="summary-body"></tbody></table></div></section>
<section id="flanking"><h2>2. Flanking gene diagram</h2>{flanks}</section>
<section><h2>3. Interactive trees</h2><details class="figure-notes"><summary>Tree display and rooting notes</summary><p>Open a tree from the summary. The initial view uses the saved analysis root, keeps paths to the query and MSMH_OUT reference visible, and collapses other clades of four or more tips. Mixed-taxonomy clades are explicitly labelled. Click internal nodes to expand or collapse; drag to pan and use the wheel to zoom.</p><p class="notice">Root status: {unique} unique MAD roots; {ambiguous} ambiguous MAD roots. A displayed root is not proof that its position is uniquely resolved. Alternative-root views and display changes do not change the reported HGT direction, scores or dates.</p></details></section>
{retained}
<section><details class="figure-notes"><summary>Interpretation notes</summary><p>QueryNode and PartnerNode label the query side and partner side without assuming transfer direction. DNtime and RNtime represent taxonomic [Crown-Stem] evolutionary lineage intervals from TimeLine, whereas conditional timeHGT values estimate the recipient-stem divergence window bounded by donor/recipient coexistence. Inspect age-bound sensitivity in Details.</p><p>All reference-homolog comparisons strictly extract MSMH_OUT (the true outside homolog on the foreign partner clade; MSMH_IN is never mixed in). Non-intron evolutionary comparisons include HGT (Pro-HGT / Euk-HGT), CORE and MSMH_OUT, whereas intron comparisons specifically evaluate Euk-HGT, CORE and eukaryotic MSMH_OUT alongside splice-site Shannon information logos (0-2 bits).</p><p>EXF IDs represent global sequence-similarity families, not proven orthogroups or duplication events. Swiss-Prot terms are homology-based transfers. Missing evidence stays NA.</p></details></section>
<footer class="credits">Offline tree viewer: <a href="https://github.com/veg/phylotree.js/">phylotree.js 2.6.1</a> Newick parser and <a href="https://d3js.org/">D3</a> layout/zoom. All tree data and viewer code are embedded; nothing is uploaded. External annotation links open only when clicked.</footer>
</main>
<div id="gene-dialog" class="modal" role="dialog" aria-labelledby="gene-title" hidden><div class="modal-panel"><div class="modal-heading"><h2 id="gene-title">Gene details</h2><button data-close="gene-dialog">Close ×</button></div><div id="gene-content" class="modal-body"></div></div></div>
<div id="tree-dialog" class="modal" role="dialog" aria-labelledby="tree-title" hidden><div class="modal-panel"><div class="modal-heading"><h2 id="tree-title">Gene tree</h2><button data-close="tree-dialog">Close ×</button></div>
<div class="tree-controls"><p id="root-note" class="notice"></p><div class="toolbar"><label>Root <select id="root-choice"></select></label><label>Layout <select id="tree-layout"><option value="rect">Rectangular</option><option value="radial">Radial</option></select></label><label>Branches <select id="tree-scale"><option value="length">Branch lengths</option><option value="topology">Topology only</option></select></label><label>Text <input id="tree-font" type="range" min="8" max="20" value="12"></label><label>Spacing <input id="tree-spacing" type="range" min="12" max="40" value="22"></label><label><input id="full-labels" type="checkbox">Full labels</label><label><input id="show-support" type="checkbox">Support labels</label></div>
<div class="toolbar"><button id="tree-plus" aria-label="Zoom in">+</button><button id="tree-minus" aria-label="Zoom out">−</button><button id="tree-fit">Fit</button><button id="tree-focus">Focus query</button><button id="tree-expand">Expand all</button><button id="tree-rotate">Rotate selected clade</button><button id="tree-reset">Reset analysis root</button><input id="tip-search" type="search" placeholder="Find a tip..." aria-label="Search tree tips"><button id="tree-find">Find</button><button id="tree-svg">Save SVG</button><button id="tree-newick">Save Newick</button></div>
<div class="toolbar tree-legend"><span><i class="swatch" style="background:#c24134"></i>Query</span><span><i class="swatch" style="background:#087f77"></i>MSMH_IN reference</span><span><i class="swatch" style="background:#8054b6"></i>MSMH_OUT reference</span><span><i class="swatch" style="background:#66758c"></i>Other tip</span><span class="muted">Node click: collapse / expand. Hover: full name or branch support.</span></div></div>
<div id="tree-canvas"></div><div class="tree-footer"><span id="tree-count"></span><span id="node-status">Select a node to inspect it.</span></div></div></div>
<script type="application/json" id="hgt-data">{payload}</script><script>{js}</script></body></html>'''.format(
        name=html.escape(name), css=css, timestamp=timestamp, stats=stats, table_url=relative_url(table, output),
        flanks=flanks, family_note=family_note, unique=root_counts.get('mad_unique', 0),
        ambiguous=root_counts.get('mad_ambiguous', 0), retained=''.join(retained), payload=payload, js=js)
    if re.search(r'[\u4e00-\u9fff]', body):
        raise ValueError('Chinese text found in report; all report content must be English')
    output.parent.mkdir(parents=True, exist_ok=True)
    temp = output.with_name(output.name + '.tmp')
    temp.write_text(body)
    temp.replace(output)
    assert digest(table) == table_hash
    result = {'status': 'RENDERED', 'rows': len(rows), 'annotation_counts': counts, 'root_counts': root_counts,
              'flank_code_counts': flank_counts, 'tree_sources': tree_sources, 'table_sha256': table_hash,
              'html_sha256': digest(output), 'html_bytes': output.stat().st_size, 'output': str(output),
              'recomputed_search_rooting_direction_or_dates': False, 'viewer': 'phylotree.js 2.6.1 parser + D3 layout and zoom'}
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--workdir', required=True)
    ap.add_argument('--existing-report', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--receipt', required=True)
    a = ap.parse_args()
    result = render(a.workdir, a.existing_report, a.output)
    Path(a.receipt).write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'tree_sources'}, indent=2))
