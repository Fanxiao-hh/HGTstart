"""Pure-offline publication-grade vector Metabolic Pathway plotter (dev19.11).

Selects the top 3-4 HGT-impacted / enriched metabolic pathways from `HGT_final_info.txt`
(`KO`, `KEGGTerm`, `GOTerm`, `PfamTerm`, `PANTHERTerm`, `EGGNOGTerm`) combined with
`compare/functional_enrichment/` statistics, and renders crisp vector pathway topology
diagrams (`reportdir/metabolic_pathways.{pdf,svg,png}` + individual pathway cards)
with Type-42 TrueType fonts and zero external network dependencies.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import html
import json
import math
import os
from pathlib import Path
import re
from typing import Dict, List, Optional, Set, Tuple
from urllib.parse import quote

try:
    from .taxonomy_canonical import canonical_clade_for_leaf
except ImportError:
    from taxonomy_canonical import canonical_clade_for_leaf

NA_SET = {'', '.', '-', 'NA', 'N/A', 'None', None}
KO_RE = re.compile(r'\b(K\d{5})\b')
EC_RE = re.compile(r'(?:EC[:\s]|\[EC:)(\d+\.\d+\.\d+\.\d+)\b')
PFAM_RE = re.compile(r'\b(PF\d{5})\b')
PTHR_RE = re.compile(r'\b(PTHR\d{5})\b')
GO_RE = re.compile(r'\b(GO:\d{7})\b')
MAP_RE = re.compile(r'\b(map\d{5})\b')

DONOR_BADGE_COLORS: Dict[str, Tuple[str, str]] = {
    'Bacteria': ('#dc2626', '#fef2f2'),
    'Archaea': ('#b91c1c', '#fef2f2'),
    'Fungi': ('#ea580c', '#fff7ed'),
    'Metazoa': ('#4f46e5', '#eef2ff'),
    'Stramenopiles': ('#0d9488', '#f0fdfa'),
    'Alveolata': ('#0891b2', '#ecfeff'),
    'Cryptophyta': ('#0284c7', '#f0f9ff'),
    'Haptophyta': ('#0f766e', '#f0fdfa'),
    'Rhizaria': ('#059669', '#ecfdf5'),
    'Chromalveolate': ('#0d9488', '#f0fdfa'),
    'Viridiplantae': ('#16a34a', '#f0fdf4'),
    'Rhodophyta': ('#db2777', '#fdf2f8'),
    'Glaucophyta': ('#0284c7', '#f0f9ff'),
    'Amoebozoa': ('#7c3aed', '#f5f3ff'),
    'Excavata': ('#9333ea', '#faf5ff'),
    'Viruses': ('#6d28d9', '#f5f3ff'),
}


def _load_templates() -> List[dict]:
    p = Path(__file__).resolve().parent / 'data' / 'metabolic_pathway_templates.json'
    if not p.is_file():
        return []
    return json.loads(p.read_text(encoding='utf-8')).get('pathways', [])


def _donor_label(msmh_out: str) -> str:
    if not msmh_out or msmh_out in NA_SET:
        return 'Foreign'
    first = msmh_out.split(',')[0].strip()
    clade = canonical_clade_for_leaf(first)
    return clade if clade and clade != 'NA' else first.split('--')[0]


def _read_hgt_rows(workdir: Path) -> List[dict]:
    info_p = workdir / 'HGT_final_info.txt'
    if not info_p.is_file():
        return []
    with info_p.open(encoding='utf-8', errors='ignore') as fh:
        lines = [ln for ln in fh.read().splitlines() if ln.strip()]
    if len(lines) < 2:
        return []
    reader = csv.DictReader(lines, delimiter='\t')
    return [{k.lstrip('#'): v for k, v in r.items()} for r in reader]


def _load_enrichment_pvalues(workdir: Path) -> Tuple[Dict[str, dict], Dict[str, dict]]:
    """Return `(kegg_tests_by_map, go_tests_by_term)` from `compare/functional_enrichment`."""
    kegg_by_map: Dict[str, dict] = {}
    go_by_term: Dict[str, dict] = {}
    for rel in ('compare/functional_enrichment', 'Functional_enrichment'):
        enr_dir = workdir / rel
        if not enr_dir.is_dir():
            continue
        kp = enr_dir / 'KEGG.tests.tsv'
        if kp.is_file():
            with kp.open(encoding='utf-8', errors='ignore') as fh:
                for row in csv.DictReader(fh, delimiter='\t'):
                    term = row.get('term', '')
                    if term:
                        kegg_by_map[term] = row
        for gns in ('GO_BP.tests.tsv', 'GO_MF.tests.tsv', 'GO_CC.tests.tsv'):
            gp = enr_dir / gns
            if gp.is_file():
                with gp.open(encoding='utf-8', errors='ignore') as fh:
                    for row in csv.DictReader(fh, delimiter='\t'):
                        term = row.get('term', '')
                        if term:
                            go_by_term[term] = row
        break
    return kegg_by_map, go_by_term


def _extract_gene_features(row: dict) -> dict:
    short = row.get('Shortname', '')
    ko_set = set(KO_RE.findall(str(row.get('KO', '')) + ' ' + str(row.get('KEGGTerm', ''))))
    ec_set = set(EC_RE.findall(str(row.get('KEGGTerm', '')) + ' ' + str(row.get('GOTerm', '')) + ' ' + str(row.get('PANTHERTerm', ''))))
    pfam_set = set(PFAM_RE.findall(str(row.get('PfamTerm', ''))))
    pthr_set = set(PTHR_RE.findall(str(row.get('PANTHERTerm', ''))))
    go_set = set(GO_RE.findall(str(row.get('GOTerm', ''))))
    map_set = set(MAP_RE.findall(str(row.get('KEGGTerm', ''))))
    donor = _donor_label(row.get('MSMH_OUT') or row.get('MMSH_OUT') or '')
    return {
        'shortname': short,
        'kos': ko_set,
        'ecs': ec_set,
        'pfams': pfam_set,
        'panthers': pthr_set,
        'gos': go_set,
        'maps': map_set,
        'donor': donor,
        'row': row,
    }


def select_featured_pathways(workdir: Path, max_pathways: int = 4) -> List[dict]:
    """Match HGT candidates onto curated KEGG reaction templates (+ dynamic enriched pathways)."""
    rows = _read_hgt_rows(workdir)
    if not rows:
        return []
    gene_feats = [_extract_gene_features(r) for r in rows if r.get('Shortname') not in NA_SET]
    if not gene_feats:
        return []

    kegg_tests, go_tests = _load_enrichment_pvalues(workdir)
    templates = _load_templates()
    candidates: List[dict] = []

    for tpl in templates:
        pid = tpl['id']
        steps_out = []
        pathway_genes: Dict[str, dict] = {}
        hit_step_count = 0

        for step in tpl.get('steps', []):
            s_kos = set(step.get('kos', []))
            s_ecs = set(step.get('ecs', [])) if 'ecs' in step else ({step['ec']} if step.get('ec') else set())
            s_pfams = set(step.get('pfams', []))
            s_pthrs = set(step.get('panthers', []))

            matched_genes = []
            for gf in gene_feats:
                if (
                    (s_kos & gf['kos'])
                    or (s_ecs & gf['ecs'])
                    or (s_pfams & gf['pfams'])
                    or (s_pthrs & gf['panthers'])
                ):
                    matched_genes.append(gf)
                    pathway_genes[gf['shortname']] = gf

            if matched_genes:
                hit_step_count += 1
            step_copy = dict(step)
            step_copy['matched_genes'] = matched_genes
            step_copy['is_hgt'] = bool(matched_genes)
            steps_out.append(step_copy)

        if hit_step_count == 0:
            continue

        # Determine best enrichment P-value from KEGG or associated GO biological process
        best_p = None
        best_q = None
        if pid in kegg_tests:
            try:
                best_p = float(kegg_tests[pid]['p_value'])
                best_q = float(kegg_tests[pid]['q_value'])
            except (KeyError, ValueError, TypeError):
                pass
        for gt in tpl.get('go_terms', []):
            if gt in go_tests:
                try:
                    gp = float(go_tests[gt]['p_value'])
                    gq = float(go_tests[gt]['q_value'])
                    if best_p is None or gp < best_p:
                        best_p, best_q = gp, gq
                except (KeyError, ValueError, TypeError):
                    pass

        neg_log_p = -math.log10(max(best_p, 1e-30)) if best_p is not None else 0.0
        # Composite biological relevance score: distinct HGT enzymatic steps + gene count + enrichment
        score = hit_step_count * 3.5 + min(len(pathway_genes), 8) * 1.1 + min(neg_log_p, 10.0) * 1.2
        candidates.append({
            'id': pid,
            'name': tpl['name'],
            'category': tpl.get('category', 'Metabolism'),
            'metabolites': list(tpl['metabolites']),
            'steps': steps_out,
            'hit_step_count': hit_step_count,
            'total_steps': len(steps_out),
            'genes': list(pathway_genes.values()),
            'p_value': best_p,
            'q_value': best_q,
            'neg_log10_p': round(neg_log_p, 3) if best_p is not None else None,
            'score': round(score, 4),
        })

    # Dynamic fallback if fewer than 2 curated templates matched but KO/GO/eggNOG annotations exist
    if len(candidates) < 2:
        go_groups: Dict[str, List[dict]] = defaultdict(list)
        go_names: Dict[str, str] = {}
        for gf in gene_feats:
            raw_go = str(gf['row'].get('GOTerm', ''))
            if raw_go in NA_SET:
                continue
            for item in raw_go.split(';'):
                m = re.match(r'^\s*(GO:\d{7})\s+P:(.+?)\s*$', item)
                if m:
                    gid, gname = m.group(1), m.group(2)
                    go_names[gid] = gname
                    go_groups[gid].append(gf)
        covered_genes = {g['shortname'] for c in candidates for g in c['genes']}
        for gid, gfs in sorted(go_groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            novel = [g for g in gfs if g['shortname'] not in covered_genes]
            if not novel:
                continue
            p_val = None
            q_val = None
            if gid in go_tests:
                try:
                    p_val = float(go_tests[gid]['p_value'])
                    q_val = float(go_tests[gid]['q_value'])
                except (KeyError, ValueError, TypeError):
                    pass
            # Build clean 3-node catalytic module
            enz_label = next((next(iter(g['kos'])) for g in gfs if g['kos']), gid)
            candidates.append({
                'id': gid,
                'name': go_names[gid][:54].capitalize(),
                'category': 'GO Biological Process module',
                'metabolites': ['Cellular precursor', 'Catalytic intermediate', 'Pathway product'],
                'steps': [
                    {
                        'from': 0, 'to': 1, 'enzyme': enz_label,
                        'full_name': go_names[gid][:40], 'ec': '',
                        'kos': sorted({k for g in gfs for k in g['kos']})[:2],
                        'matched_genes': gfs, 'is_hgt': True,
                    },
                    {
                        'from': 1, 'to': 2, 'enzyme': 'Host pathway',
                        'full_name': 'Downstream metabolic integration', 'ec': '',
                        'kos': [], 'matched_genes': [], 'is_hgt': False,
                    },
                ],
                'hit_step_count': 1,
                'total_steps': 2,
                'genes': gfs,
                'p_value': p_val,
                'q_value': q_val,
                'neg_log10_p': round(-math.log10(max(p_val, 1e-30)), 3) if p_val is not None else None,
                'score': 2.5 + len(gfs) * 0.8,
            })
            covered_genes.update(g['shortname'] for g in gfs)
            if len(candidates) >= max_pathways:
                break

    candidates.sort(key=lambda c: (-c['score'], -c['hit_step_count'], -len(c['genes']), c['id']))
    return candidates[:max_pathways]


def _draw_single_pathway_ax(ax, pw: dict, panel_letter: str = '') -> None:
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
    import textwrap

    ax.set_xlim(0.0, 100.0)
    ax.set_ylim(0.0, 42.0)
    ax.axis('off')

    # Outer card container
    card = FancyBboxPatch(
        (0.6, 0.8), 98.8, 40.4,
        boxstyle='round,pad=0.3,rounding_size=1.8',
        facecolor='#ffffff', edgecolor='#cbd5e1', linewidth=1.0, zorder=1,
    )
    ax.add_patch(card)

    # Top header banner
    banner = FancyBboxPatch(
        (0.6, 33.8), 98.8, 7.4,
        boxstyle='round,pad=0.3,rounding_size=1.8',
        facecolor='#f8fafc', edgecolor='#cbd5e1', linewidth=0.9, zorder=2,
    )
    ax.add_patch(banner)

    # Map ID pill
    id_pill = FancyBboxPatch(
        (2.4, 35.4), 10.6, 4.1,
        boxstyle='round,pad=0.2,rounding_size=1.0',
        facecolor='#1e3a8a', edgecolor='none', zorder=3,
    )
    ax.add_patch(id_pill)
    prefix_txt = f"{panel_letter}  " if panel_letter else ""
    ax.text(7.7, 37.45, pw['id'], ha='center', va='center', fontsize=7.6,
            fontweight='bold', color='#ffffff', zorder=4)
    if prefix_txt:
        ax.text(1.4, 39.8, panel_letter, ha='left', va='center', fontsize=10.5,
                fontweight='bold', color='#0f172a', zorder=5)

    ax.text(14.5, 37.9, pw['name'], ha='left', va='center', fontsize=9.6,
            fontweight='bold', color='#0f172a', zorder=4)
    ax.text(14.5, 35.1, pw.get('category', 'Metabolic pathway'), ha='left', va='center',
            fontsize=7.1, color='#64748b', zorder=4)

    # Right-aligned HGT count + enrichment significance badge
    n_steps = pw['hit_step_count']
    n_genes = len(pw['genes'])
    if pw.get('neg_log10_p') is not None and pw['neg_log10_p'] > 0:
        stat_str = f"HGT: {n_steps}/{pw['total_steps']} steps ({n_genes} gene{'s' if n_genes != 1 else ''})  |  -log10(P) = {pw['neg_log10_p']:.2f}"
    else:
        stat_str = f"HGT: {n_steps}/{pw['total_steps']} steps ({n_genes} candidate gene{'s' if n_genes != 1 else ''})"
    stat_pill = FancyBboxPatch(
        (64.5, 35.3), 33.2, 4.2,
        boxstyle='round,pad=0.2,rounding_size=1.1',
        facecolor='#fffbeb', edgecolor='#f59e0b', linewidth=0.9, zorder=3,
    )
    ax.add_patch(stat_pill)
    ax.text(81.1, 37.4, stat_str, ha='center', va='center', fontsize=7.0,
            fontweight='bold', color='#92400e', zorder=4)

    metabolites = pw['metabolites']
    n_met = len(metabolites)
    if n_met < 2:
        return

    margin_x = 8.8
    span_x = 100.0 - 2.0 * margin_x
    xs = [margin_x + i * (span_x / (n_met - 1)) for i in range(n_met)]
    met_y = 14.5
    pill_w = min(14.6, (span_x / (n_met - 1)) * 0.56)
    pill_h = 6.2

    # Draw Metabolite Capsules
    for mx, mlabel in zip(xs, metabolites):
        mp = FancyBboxPatch(
            (mx - pill_w / 2.0, met_y - pill_h / 2.0), pill_w, pill_h,
            boxstyle='round,pad=0.25,rounding_size=2.4',
            facecolor='#f1f5f9', edgecolor='#64748b', linewidth=1.05, zorder=4,
        )
        ax.add_patch(mp)
        wrapped = '\n'.join(textwrap.wrap(mlabel, width=14))
        ax.text(mx, met_y, wrapped, ha='center', va='center', fontsize=7.1,
                fontweight='bold', color='#1e293b', zorder=5)

    # Draw Directed Catalytic Arrows + Enzyme Callout Cards
    for idx_s, step in enumerate(pw['steps']):
        i_from, i_to = step['from'], step['to']
        if i_from >= n_met or i_to >= n_met:
            continue
        x1 = xs[i_from] + pill_w / 2.0 + 0.45
        x2 = xs[i_to] - pill_w / 2.0 - 0.45
        mid_x = 0.5 * (xs[i_from] + xs[i_to])
        is_hgt = step.get('is_hgt', False)

        arrow_col = '#d97706' if is_hgt else '#94a3b8'
        arrow_lw = 2.2 if is_hgt else 1.35
        arr = FancyArrowPatch(
            (x1, met_y), (x2, met_y),
            arrowstyle='-|>,head_length=5.5,head_width=3.2',
            connectionstyle='arc3,rad=0.0',
            color=arrow_col, linewidth=arrow_lw, zorder=3,
        )
        ax.add_patch(arr)

        # Alternate vertical callout placement slightly or keep HGT cards prominent above
        box_w = min(18.2, (span_x / (n_met - 1)) * 0.90)
        if is_hgt:
            box_y = 20.6
            box_h = 10.8
            ebox = FancyBboxPatch(
                (mid_x - box_w / 2.0, box_y), box_w, box_h,
                boxstyle='round,pad=0.25,rounding_size=1.2',
                facecolor='#fffbeb', edgecolor='#d97706', linewidth=1.45, zorder=6,
            )
            ax.add_patch(ebox)
            # Connector stem from callout card to catalytic arrow midpoint
            ax.plot([mid_x, mid_x], [met_y + 0.6, box_y], color='#d97706',
                    lw=1.1, ls='-', zorder=5)
            ax.scatter([mid_x], [met_y], s=26, facecolor='#f59e0b',
                       edgecolor='#ffffff', linewidth=0.8, zorder=6)

            ko_tok = step['kos'][0] if step.get('kos') else (f"EC {step['ec']}" if step.get('ec') else '')
            enz_hdr = f"{step['enzyme']} ({ko_tok})" if ko_tok else step['enzyme']
            ax.text(mid_x, box_y + box_h - 2.1, enz_hdr[:24], ha='center', va='center',
                    fontsize=7.2, fontweight='bold', color='#92400e', zorder=7)

            genes = step['matched_genes']
            first_gene = genes[0]['shortname']
            gene_lbl = f"{first_gene} (+{len(genes) - 1})" if len(genes) > 1 else first_gene
            ax.text(mid_x, box_y + 5.3, gene_lbl[:22], ha='center', va='center',
                    fontsize=6.6, color='#1e293b', fontweight='bold', zorder=7)

            donor_counts = Counter(g['donor'] for g in genes)
            top_donor = donor_counts.most_common(1)[0][0]
            d_fg, d_bg = DONOR_BADGE_COLORS.get(top_donor, ('#b45309', '#fef3c7'))
            dpill_w = min(box_w - 2.2, max(8.8, len(top_donor) * 0.72 + 2.4))
            dpill = FancyBboxPatch(
                (mid_x - dpill_w / 2.0, box_y + 0.9), dpill_w, 2.7,
                boxstyle='round,pad=0.15,rounding_size=0.8',
                facecolor=d_bg, edgecolor=d_fg, linewidth=0.85, zorder=7,
            )
            ax.add_patch(dpill)
            ax.text(mid_x, box_y + 2.25, f"Donor: {top_donor}"[:20], ha='center', va='center',
                    fontsize=6.1, fontweight='bold', color=d_fg, zorder=8)
        else:
            box_y = 3.2
            box_h = 6.2
            hbox = FancyBboxPatch(
                (mid_x - box_w / 2.0, box_y), box_w, box_h,
                boxstyle='round,pad=0.2,rounding_size=1.0',
                facecolor='#f8fafc', edgecolor='#cbd5e1', linewidth=0.85, zorder=5,
            )
            ax.add_patch(hbox)
            ax.plot([mid_x, mid_x], [box_y + box_h, met_y - 0.6], color='#cbd5e1',
                    lw=0.9, ls='--', zorder=2)
            ec_sub = f"EC {step['ec']}" if step.get('ec') else 'Host native'
            ax.text(mid_x, box_y + box_h - 2.1, step['enzyme'][:20], ha='center', va='center',
                    fontsize=6.8, fontweight='bold', color='#475569', zorder=6)
            ax.text(mid_x, box_y + 1.8, ec_sub[:20], ha='center', va='center',
                    fontsize=6.0, color='#64748b', zorder=6)


def render_metabolic_pathways(workdir: str | Path, outdir: str | Path, max_pathways: int = 4) -> str:
    """Render composite & per-pathway vector diagrams into `outdir` and return HTML fragment."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'],
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
        'savefig.facecolor': 'white',
    })

    wdir = Path(workdir)
    odir = Path(outdir)
    odir.mkdir(parents=True, exist_ok=True)

    featured = select_featured_pathways(wdir, max_pathways=max_pathways)
    if not featured:
        return ''

    # 1. Save composite multi-pathway vector figure (`metabolic_pathways.{pdf,svg,png}`)
    n_pw = len(featured)
    fig_h = max(3.3, 3.05 * n_pw + 0.55)
    fig, axes = plt.subplots(n_pw, 1, figsize=(11.6, fig_h), squeeze=False)
    for idx, pw in enumerate(featured):
        letter = chr(ord('a') + idx) if n_pw > 1 else ''
        _draw_single_pathway_ax(axes[idx][0], pw, panel_letter=letter)
    fig.suptitle(
        'Featured Metabolic Pathways Impacted by Horizontally Transferred Enzymes',
        fontsize=12.5, fontweight='bold', color='#0f172a', y=0.995,
    )
    fig.tight_layout(rect=[0.0, 0.01, 1.0, 0.975])
    comp_base = odir / 'metabolic_pathways'
    fig.savefig(str(comp_base) + '.svg', format='svg', bbox_inches='tight')
    fig.savefig(str(comp_base) + '.pdf', format='pdf', dpi=300, bbox_inches='tight')
    fig.savefig(str(comp_base) + '.png', format='png', dpi=240, bbox_inches='tight')
    plt.close(fig)

    # 2. Save individual pathway vector cards + provenance TSV + summary JSON
    point_rows = []
    summary_records = []
    for pw in featured:
        safe_id = re.sub(r'[^A-Za-z0-9_.-]', '_', pw['id'])
        s_fig, s_ax = plt.subplots(1, 1, figsize=(11.4, 3.25))
        _draw_single_pathway_ax(s_ax, pw, panel_letter='')
        s_fig.tight_layout()
        p_base = odir / f'pathway_{safe_id}'
        s_fig.savefig(str(p_base) + '.svg', format='svg', bbox_inches='tight')
        s_fig.savefig(str(p_base) + '.pdf', format='pdf', dpi=300, bbox_inches='tight')
        s_fig.savefig(str(p_base) + '.png', format='png', dpi=220, bbox_inches='tight')
        plt.close(s_fig)

        step_summaries = []
        for st in pw['steps']:
            substrate = pw['metabolites'][st['from']]
            product = pw['metabolites'][st['to']]
            genes = [g['shortname'] for g in st['matched_genes']]
            donors = sorted({g['donor'] for g in st['matched_genes']})
            step_summaries.append({
                'enzyme': st['enzyme'],
                'full_name': st.get('full_name', ''),
                'ec': st.get('ec', 'NA') or 'NA',
                'kos': st.get('kos', []),
                'substrate': substrate,
                'product': product,
                'is_hgt': st['is_hgt'],
                'hgt_genes': genes,
                'donors': donors,
            })
            for g in st['matched_genes']:
                point_rows.append({
                    'pathway_id': pw['id'],
                    'pathway_name': pw['name'],
                    'enzyme': st['enzyme'],
                    'enzyme_full_name': st.get('full_name', ''),
                    'ec': st.get('ec', 'NA') or 'NA',
                    'ko': ';'.join(sorted(g['kos'])) or (';'.join(st.get('kos', [])) or 'NA'),
                    'substrate': substrate,
                    'product': product,
                    'gene_id': g['shortname'],
                    'donor_clade': g['donor'],
                    'enrichment_p': pw['p_value'] if pw['p_value'] is not None else 'NA',
                })
        summary_records.append({
            'id': pw['id'],
            'name': pw['name'],
            'category': pw['category'],
            'hit_step_count': pw['hit_step_count'],
            'total_steps': pw['total_steps'],
            'hgt_gene_count': len(pw['genes']),
            'p_value': pw['p_value'],
            'q_value': pw['q_value'],
            'steps': step_summaries,
        })

    pts_path = odir / 'metabolic_pathways.points.tsv'
    pts_cols = ['pathway_id', 'pathway_name', 'enzyme', 'enzyme_full_name', 'ec', 'ko',
                'substrate', 'product', 'gene_id', 'donor_clade', 'enrichment_p']
    with pts_path.open('w', newline='', encoding='utf-8') as fh:
        writer = csv.DictWriter(fh, fieldnames=pts_cols, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(point_rows)

    (odir / 'metabolic_pathways.summary.json').write_text(
        json.dumps({'schema': 1, 'featured_pathways': summary_records}, indent=2) + '\n',
        encoding='utf-8',
    )

    # 3. Build rich self-contained HTML module
    svg_txt = (comp_base.with_suffix('.svg')).read_text(encoding='utf-8')
    if '<svg' in svg_txt:
        svg_txt = svg_txt[svg_txt.index('<svg'):]

    esc = html.escape
    parts = [
        '<div id="metabolic-pathways" class="metabolic-pathways-module">',
        '<p class="muted">Directed catalytic reaction networks showing how horizontally acquired enzymes '
        '(warm amber callouts with foreign donor clade badges) integrate with host-native metabolic steps '
        '(slate cards). Metabolite capsules denote canonical pathway intermediates.</p>',
        f'<div class="pathway-composite-svg">{svg_txt}</div>',
        '<div class="figure-downloads">'
        '<a href="metabolic_pathways.pdf" download>Download composite PDF</a> · '
        '<a href="metabolic_pathways.svg" download>Download SVG</a> · '
        '<a href="metabolic_pathways.points.tsv" download>Download enzyme-step mapping (TSV)</a> · '
        '<a href="metabolic_pathways.summary.json" download>Download pathway topology JSON</a>'
        '</div>',
        '<div class="scroll-table"><table><thead><tr>'
        '<th>Pathway</th><th>Catalytic Step (Substrate &rarr; Product)</th>'
        '<th>Enzyme (KO / EC)</th><th>HGT Candidate Genes</th><th>Donor Lineage (MSMH_OUT)</th><th>Single Card</th>'
        '</tr></thead><tbody>',
    ]
    for rec in summary_records:
        safe_id = re.sub(r'[^A-Za-z0-9_.-]', '_', rec['id'])
        card_pdf = quote(f'pathway_{safe_id}.pdf', safe='/._-')
        for st in rec['steps']:
            if not st['is_hgt']:
                continue
            ko_ec = ', '.join(st['kos'][:2])
            if st['ec'] != 'NA':
                ko_ec = (ko_ec + ' · ' if ko_ec else '') + f"EC {st['ec']}"
            enz_disp = f"<strong>{esc(st['enzyme'])}</strong>" + (f" <span class='muted'>({esc(ko_ec)})</span>" if ko_ec else '')
            rxn_disp = f"{esc(st['substrate'])} &rarr; {esc(st['product'])}"
            genes_disp = ', '.join(f"<code>{esc(g)}</code>" for g in st['hgt_genes'])
            donors_disp = ', '.join(esc(d) for d in st['donors'])
            parts.append(
                f"<tr><td><strong>{esc(rec['id'])}</strong> {esc(rec['name'])}</td>"
                f"<td>{rxn_disp}</td><td>{enz_disp}</td><td>{genes_disp}</td>"
                f"<td>{donors_disp}</td>"
                f"<td><a href='{card_pdf}' download>PDF</a></td></tr>"
            )
    parts.append('</tbody></table></div></div>')
    return ''.join(parts)
