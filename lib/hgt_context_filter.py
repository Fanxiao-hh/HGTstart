"""Physical genomic context of HGT candidates, before any candidates are removed."""
import argparse


def positive_flank_n(value):
    """CLI and API validation shared by the callers and inference block."""
    try:
        n = int(value)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError('flank_n must be a positive integer')
    if n < 1 or str(value).strip() != str(n):
        raise argparse.ArgumentTypeError('flank_n must be a positive integer')
    return n


def candidate_context(locations, candidates, flank_n):
    """Return one record per candidate ID; adjacent HGTs share outer boundaries.

    Density always counts original physical loci, including each adjacent HGT
    locus. Flanks skip only the candidate's own contiguous HGT run; other loci
    outside that run count individually. No verdict changes the candidate set.
    """
    flank_n = positive_flank_n(flank_n)
    candidates = set(candidates)
    chromosomes = locations.get('genechrom', {})
    positions = locations.get('genelocationt', {})
    loci = locations.get('genelocation', {})
    by_chrom = {}
    result = {}
    for gene in candidates:
        chrom = chromosomes.get(gene)
        pos = positions.get(chrom, {}).get(gene)
        if pos is None:
            result[gene] = {'chrom': None, 'reasons': ['missing_gene_location']}
        else:
            by_chrom.setdefault(chrom, {}).setdefault(pos, []).append(gene)

    for chrom, hgt_positions in by_chrom.items():
        ordered = sorted(loci[chrom])
        total = len(ordered)
        hgt_count = len(hgt_positions)
        for local in locations.get('contig_groups', {}).get(chrom, [ordered]):
            ring=chrom in locations.get('contig_rings',())
            ordered=local
            if ring and ordered[0] in hgt_positions and ordered[-1] in hgt_positions:
                cut=next((j for j,p in enumerate(ordered) if p not in hgt_positions),0)
                ordered=ordered[cut:]+ordered[:cut]
            i = 0
            while i < len(ordered):
                if ordered[i] not in hgt_positions:
                    i += 1
                    continue
                end = i
                while end + 1 < len(ordered) and ordered[end + 1] in hgt_positions:
                    end += 1
                members = sorted(g for p in ordered[i:end + 1] for g in hgt_positions[p])
                reasons = []
                if 2 * hgt_count > total:
                    reasons.append('scaffold_hgt_gt_half')
                available=(len(ordered)-(end-i+1))//2
                up=available if ring else i
                down=available if ring else len(ordered)-end-1
                if up < flank_n:
                    reasons.append('insufficient_upstream_genes')
                if down < flank_n:
                    reasons.append('insufficient_downstream_genes')
                for gene in members:
                    result[gene] = {
                        'chrom': chrom, 'total_genes': total, 'hgt_genes': hgt_count,
                        'hgt_fraction': hgt_count / total,
                        'block_start': ordered[i], 'block_end': ordered[end],
                        'block_genes': end - i + 1, 'block_members': tuple(members),
                        'upstream_genes': up, 'downstream_genes': down,
                        'up_positions': [ordered[(i-k)%len(ordered)] for k in range(1,min(up,flank_n)+1)],
                        'down_positions': [ordered[(end+k)%len(ordered)] for k in range(1,min(down,flank_n)+1)],
                        'reasons': list(reasons),
                    }
                i = end + 1
    return result
