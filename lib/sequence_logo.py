"""Publication-grade Shannon information content (0-2 bits) splice-site sequence logo.

Renders crisp vector nucleotide glyphs (matplotlib TextPath + Affine2D) for
5' donor (+1..+10) and 3' acceptor (-10..-1) intron boundaries across HGT/CORE/MSMH_OUT
cohorts, matching manuscript Figure 4E style.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

NT_COLORS: Dict[str, str] = {
    'G': '#E69F00',  # amber / orange
    'T': '#2E7D32',  # forest green
    'A': '#B22222',  # brick red
    'C': '#1D4ED8',  # royal blue
}
BASES = ('A', 'C', 'G', 'T')


def compute_information_matrix(
    sequences: Sequence[str],
    width: int = 10,
    from_start: bool = True,
) -> Tuple[int, List[Dict[str, float]], List[float]]:
    """Return `(valid_n, freq_per_pos, info_bits_per_pos)` on `0..2` bits scale."""
    counts = [{b: 0 for b in BASES} for _ in range(width)]
    valid_n = 0
    for raw in sequences:
        if not raw or len(raw) < width:
            continue
        sub = (raw[:width] if from_start else raw[-width:]).upper()
        if len(sub) < width:
            continue
        valid_n += 1
        for i, ch in enumerate(sub):
            if ch in counts[i]:
                counts[i][ch] += 1

    freqs: List[Dict[str, float]] = []
    info_bits: List[float] = []
    if valid_n == 0:
        for _ in range(width):
            freqs.append({b: 0.0 for b in BASES})
            info_bits.append(0.0)
        return 0, freqs, info_bits

    # Schneider & Stephens (1990) small-sample correction e_n = 3 / (2 * ln(2) * n)
    e_n = (3.0 / (2.0 * math.log(2.0) * valid_n)) if valid_n < 100 else 0.0
    for pos_counts in counts:
        col_total = sum(pos_counts.values())
        if col_total <= 0:
            freqs.append({b: 0.0 for b in BASES})
            info_bits.append(0.0)
            continue
        p = {b: pos_counts[b] / col_total for b in BASES}
        entropy = -sum(v * math.log2(v) for v in p.values() if v > 0.0)
        r_i = max(0.0, min(2.0, 2.0 - (entropy + e_n)))
        freqs.append(p)
        info_bits.append(r_i)
    return valid_n, freqs, info_bits


def _draw_logo_panel(ax, freqs: List[Dict[str, float]], info_bits: List[float], x_labels: List[str], glyph_cache: dict):
    from matplotlib.patches import PathPatch
    from matplotlib.transforms import Affine2D

    width = len(freqs)
    for pos_idx in range(width):
        x_center = pos_idx + 1.0
        r_i = info_bits[pos_idx]
        if r_i <= 1e-4:
            continue
        ordered = sorted(BASES, key=lambda b: (freqs[pos_idx][b], b))
        y_cursor = 0.0
        for base in ordered:
            h = freqs[pos_idx][base] * r_i
            if h <= 0.015:
                continue
            g_path, xmin, ymin, gw, gh = glyph_cache[base]
            tx = (
                Affine2D()
                .translate(-xmin, -ymin)
                .scale(0.84 / gw, h / gh)
                .translate(x_center - 0.42, y_cursor)
            )
            patch = PathPatch(g_path.transformed(tx), facecolor=NT_COLORS[base], edgecolor='none', lw=0.0, zorder=3)
            ax.add_patch(patch)
            y_cursor += h

    ax.set_xlim(0.4, width + 0.6)
    ax.set_ylim(0.0, 2.08)
    ax.set_yticks([0, 1, 2])
    ax.set_xticks(list(range(1, width + 1)))
    ax.set_xticklabels(x_labels, fontsize=7.5)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_linewidth(0.75)
    ax.spines['bottom'].set_linewidth(0.75)
    ax.tick_params(axis='both', labelsize=7.5, length=2.5, width=0.7)


def render_splice_motif_logo(
    cohort_sequences: List[Tuple[str, Sequence[str]]],
    output_svg: str,
    title: str = "Intron splice-site sequence conservation (5' donor and 3' acceptor)",
    width_bp: int = 10,
    also_export_pdf_png: bool = True,
) -> Tuple[str, List[str], List[list]]:
    """Render Figure 4E-style 0-2 bits vector splice-site sequence logo.

    `cohort_sequences`: ordered list of `(cohort_label, [intron_seq, ...])`.
    Writes `<stem>.svg` (and `.pdf`, `.png`, `.points.tsv` when `also_export_pdf_png=True`).
    Returns `(svg_path, summary_header, summary_rows)`.
    """
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib.font_manager import FontProperties
    import matplotlib.pyplot as plt
    from matplotlib.textpath import TextPath

    out_svg = Path(output_svg)
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    active = [(label, list(seqs)) for label, seqs in cohort_sequences if seqs]
    if not active:
        out_svg.write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="320" height="48">'
            '<text x="12" y="28" font-family="Arial,sans-serif" font-size="12" fill="#475569">'
            'No multi-exon intron sequences available for splice-site logo.</text></svg>\n'
        )
        return str(out_svg), ['cohort', 'n_introns', 'donor_GT_pct', 'acceptor_AG_pct'], []

    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['DejaVu Sans', 'Arial'],
        'svg.fonttype': 'none',
        'pdf.fonttype': 42,
    })
    fp = FontProperties(family='DejaVu Sans', weight='bold')
    glyph_cache = {}
    for base in BASES:
        tp = TextPath((0, 0), base, size=100.0, prop=fp)
        bb = tp.get_extents()
        glyph_cache[base] = (tp, bb.x0, bb.y0, max(bb.width, 1e-3), max(bb.height, 1e-3))

    nrows = len(active)
    fig_h = max(2.4, 0.98 * nrows + 0.85)
    fig, axes = plt.subplots(
        nrows, 2,
        figsize=(7.6, fig_h),
        squeeze=False,
        gridspec_kw={'wspace': 0.14, 'hspace': 0.34},
    )

    x5_labels = [f'+{i}' for i in range(1, width_bp + 1)]
    x3_labels = [f'-{width_bp - i}' for i in range(width_bp)]
    point_rows = []
    summary_header = ['cohort', 'n_introns', 'donor_pos1_2_bits', 'acceptor_pos_m2_m1_bits', 'canonical_GT_AG_pct']
    summary_rows = []

    for r_idx, (label, seqs) in enumerate(active):
        ax5, ax3 = axes[r_idx][0], axes[r_idx][1]
        n5, f5, bits5 = compute_information_matrix(seqs, width=width_bp, from_start=True)
        n3, f3, bits3 = compute_information_matrix(seqs, width=width_bp, from_start=False)
        n_eff = min(n5, n3)

        _draw_logo_panel(ax5, f5, bits5, x5_labels if r_idx == nrows - 1 else [''] * width_bp, glyph_cache)
        _draw_logo_panel(ax3, f3, bits3, x3_labels if r_idx == nrows - 1 else [''] * width_bp, glyph_cache)
        ax3.set_yticklabels([])

        ax5.set_ylabel('Bits', fontsize=8, labelpad=3)
        ax5.text(
            -0.16, 0.5, f'{label}\n(n={n_eff})',
            transform=ax5.transAxes, ha='right', va='center',
            fontsize=8.5, fontweight='bold', color='#1e293b',
        )

        if r_idx == 0:
            ax5.set_title("5' donor splice site", fontsize=9.5, fontweight='bold', pad=6, color='#0f172a')
            ax3.set_title("3' acceptor splice site", fontsize=9.5, fontweight='bold', pad=6, color='#0f172a')

        gt_ag = sum(1 for s in seqs if len(s) >= 4 and s[:2].upper() == 'GT' and s[-2:].upper() == 'AG')
        gt_ag_pct = round(100.0 * gt_ag / len(seqs), 2) if seqs else 0.0
        d_bits = round(sum(bits5[:2]), 3) if len(bits5) >= 2 else 0.0
        a_bits = round(sum(bits3[-2:]), 3) if len(bits3) >= 2 else 0.0
        summary_rows.append([label, n_eff, d_bits, a_bits, gt_ag_pct])

        for p_i in range(width_bp):
            point_rows.append({
                'cohort': label, 'site': '5prime_donor', 'position': x5_labels[p_i],
                'n_introns': n5, 'info_bits': round(bits5[p_i], 6),
                'freq_A': round(f5[p_i]['A'], 6), 'freq_C': round(f5[p_i]['C'], 6),
                'freq_G': round(f5[p_i]['G'], 6), 'freq_T': round(f5[p_i]['T'], 6),
            })
        for p_i in range(width_bp):
            point_rows.append({
                'cohort': label, 'site': '3prime_acceptor', 'position': x3_labels[p_i],
                'n_introns': n3, 'info_bits': round(bits3[p_i], 6),
                'freq_A': round(f3[p_i]['A'], 6), 'freq_C': round(f3[p_i]['C'], 6),
                'freq_G': round(f3[p_i]['G'], 6), 'freq_T': round(f3[p_i]['T'], 6),
            })

    if r_idx == nrows - 1:
        axes[-1][0].set_xlabel("Intron 5' position (bp)", fontsize=8)
        axes[-1][1].set_xlabel("Intron 3' position (bp)", fontsize=8)

    # Compact top-right base legend
    from matplotlib.patches import Patch
    handles = [Patch(facecolor=NT_COLORS[b], edgecolor='none', label=b) for b in ('G', 'T', 'A', 'C')]
    fig.legend(
        handles=handles, loc='upper right', bbox_to_anchor=(0.985, 0.99),
        ncol=4, frameon=False, fontsize=7.5, handlelength=0.9, handletextpad=0.3, columnspacing=0.8,
    )
    fig.suptitle(title, x=0.02, ha='left', y=0.985, fontsize=10.5, fontweight='bold', color='#0f172a')
    fig.subplots_adjust(left=0.17, right=0.98, top=0.86, bottom=0.13)

    stem_path = out_svg.with_suffix('')
    fig.savefig(str(out_svg), format='svg', bbox_inches='tight')
    if also_export_pdf_png:
        fig.savefig(str(stem_path) + '.pdf', format='pdf', bbox_inches='tight')
        fig.savefig(str(stem_path) + '.png', format='png', dpi=260, bbox_inches='tight')
        pts_file = Path(str(stem_path) + '.points.tsv')
        if point_rows:
            with pts_file.open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(point_rows[0].keys()), delimiter='\t', lineterminator='\n')
                writer.writeheader()
                writer.writerows(point_rows)
    plt.close(fig)
    return str(out_svg), summary_header, summary_rows
