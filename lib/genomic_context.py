"""Physical gene positions shared by HGT flank filtering and neighbour lookup.

Positions count loci, not CDS segments or transcript isoforms. Annotation order
is immaterial. IDs occurring at several loci are deliberately not available in
lookup maps: silently choosing one scaffold can invalidate a flank decision.
"""
from collections import defaultdict
import re
from urllib.parse import unquote


if __package__:
    from .contig_flanks import attach, offset, outward
else:
    from contig_flanks import attach, offset, outward

_PREFIX = re.compile(r'^(?:gene|transcript|protein|cds):', re.I)
FLANK_LOCUS_POLICY = 'cds-protein-id-min40-outward-v2'
_TRANSCRIPTS = {'mrna', 'transcript', 'ncrna', 'lncrna', 'trna', 'rrna',
                'snrna', 'snorna', 'mirna', 'pseudogenic_transcript',
                'primary_transcript'}


def _short(value):
    return _PREFIX.sub('', value)


def _aliases(values):
    return {alias for value in values if value for alias in (value, _short(value))}


def _attributes(text):
    """Accept GFF3 and GTF attributes, including mixed producer conventions."""
    result = defaultdict(list)
    for field in text.strip().strip(';').split(';'):
        field = field.strip()
        if not field:
            continue
        if '=' in field:
            key, value = field.split('=', 1)
            # Split before URL decoding so escaped commas remain part of an ID.
            values = value.split(',')
        else:
            match = re.match(r'(\S+)\s+"(.*)"\s*$', field)
            if not match:
                continue
            key, value = match.groups()
            values = [value]
        result[key.strip()].extend(unquote(v.strip().strip('"')) for v in values if v.strip())
    return dict(result)


def _read_records(path):
    chromosomes = defaultdict(list)
    with open(path, encoding='utf-8', errors='replace') as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith('##FASTA'):
                break
            if not line.strip() or line.startswith('#'):
                continue
            cols = line.rstrip('\r\n').split('\t')
            if len(cols) < 9:
                continue
            kind = cols[2].lower()
            if kind.endswith('_gene'):
                kind = 'gene'
            elif kind.endswith('rna') and kind not in _TRANSCRIPTS:
                kind = 'transcript'
            # Exon records do not create extra loci. Gene/transcript/CDS bounds
            # suffice for ordering; only CDS-linked protein-coding loci enter the final position index.
            if kind not in _TRANSCRIPTS and kind not in {'gene', 'pseudogene', 'cds'}:
                continue
            try:
                start, end = int(cols[3]), int(cols[4])
                if start < 1:
                    raise ValueError
                if end < start:
                    start, end = end, start
            except ValueError as exc:
                raise ValueError(f'{path}:{number}: invalid feature coordinates') from exc
            chromosomes[cols[0]].append({
                'kind': kind, 'start': start, 'end': end, 'strand': cols[6],
                'attrs': _attributes(cols[8]), 'line': number,
            })
    return chromosomes


def _chrom_loci(records):
    """Resolve transcript -> gene ancestry, with orphan-transcript fallback."""
    definitions = defaultdict(set)
    normalized = defaultdict(set)
    inferred_genes = defaultdict(set)
    for index, record in enumerate(records):
        a, kind = record['attrs'], record['kind']
        if kind != 'cds':
            ids = a.get('ID', []) + a.get('gene_id' if kind in {'gene', 'pseudogene'} else 'transcript_id', [])
            for identifier in ids:
                definitions[identifier].add(index)
                normalized[_short(identifier)].add(index)
        # GTF commonly has no gene or transcript lines. Use the explicit
        # gene_id/transcript_id association to collapse all of its isoforms.
        if a.get('gene_id') and kind not in {'gene', 'pseudogene'}:
            transcripts = list(a.get('transcript_id', []))
            if kind in _TRANSCRIPTS:
                transcripts += a.get('ID', [])
            elif kind == 'cds':
                transcripts += a.get('Parent', [])
            for transcript in transcripts:
                inferred_genes[transcript].update(a['gene_id'])
                inferred_genes[_short(transcript)].update(a['gene_id'])

    cache = {}

    def resolve_ref(identifier, stack):
        indexes = definitions.get(identifier) or normalized.get(_short(identifier), set())
        if indexes:
            roots = set()
            for idx in indexes:
                roots.update(resolve_record(idx, stack))
            return roots
        genes = inferred_genes.get(identifier) or inferred_genes.get(_short(identifier), set())
        if genes and not (genes == {identifier} or genes == {_short(identifier)}):
            token = ('ref', identifier)
            if token in stack:
                raise ValueError(f'cyclic annotation Parent relationship at {identifier}')
            roots = set()
            for gene in genes:
                roots.update(resolve_ref(gene, stack | {token}))
            return roots
        return {('orphan', _short(identifier))}

    def resolve_record(index, stack=frozenset()):
        if index in cache:
            return cache[index]
        token = ('record', index)
        record = records[index]
        a, kind = record['attrs'], record['kind']
        if token in stack:
            raise ValueError(f'cyclic annotation Parent relationship at line {record["line"]}')
        stack = stack | {token}
        if kind in {'gene', 'pseudogene'}:
            ids = a.get('ID') or a.get('gene_id')
            roots = {('gene', ids[0], record['start'], record['end'], record['strand'])} if ids else {('gene-coordinate', record['start'], record['end'], record['strand'])}
        else:
            refs = a.get('gene_id', []) or a.get('Parent', [])
            if not refs:
                transcripts = list(a.get('transcript_id', []))
                if kind == 'cds':
                    refs = transcripts
                else:
                    for transcript in a.get('ID', []) + transcripts:
                        refs += sorted(inferred_genes.get(transcript) or inferred_genes.get(_short(transcript), set()))
            roots = set()
            for ref in refs:
                roots.update(resolve_ref(ref, stack))
            if not roots:
                ids = (a.get('transcript_id') or a.get('protein_id') or a.get('ID')) if kind == 'cds' else (a.get('transcript_id') or a.get('ID'))
                if ids:
                    roots = {('transcript' if kind in _TRANSCRIPTS else 'orphan-cds', _short(ids[0]))}
                else:
                    # No identifier: retain an explicitly declared transcript,
                    # but never invent a locus per anonymous CDS segment.
                    if kind == 'cds':
                        roots = set()
                    else:
                        roots = {('transcript-coordinate', record['start'], record['end'], record['strand'])}
        cache[index] = roots
        return roots

    loci = {}
    for index, record in enumerate(records):
        a, kind = record['attrs'], record['kind']
        roots = resolve_record(index)
        for root in roots:
            # A multi-parent CDS can be shared across distinct genes. Its own
            # protein ID then is ambiguous, but each parent's ID still belongs
            # only to its own locus rather than to every parent locus.
            own_ids = a.get('ID', []) + a.get('protein_id', [])
            aliases = _aliases(own_ids)
            proteins = _aliases(a.get('protein_id', [])) if kind == 'cds' else set()
            transcripts, genes = set(), set()
            for field in ('gene_id', 'transcript_id', 'Parent'):
                for identifier in a.get(field, []):
                    if root not in resolve_ref(identifier, frozenset()):
                        continue
                    found = _aliases([identifier])
                    aliases.update(found)
                    if field == 'gene_id':
                        genes.update(found)
                    elif field == 'transcript_id' or kind == 'cds':
                        transcripts.update(found)
            if kind in _TRANSCRIPTS:
                transcripts.update(_aliases(a.get('ID', [])))
                transcripts.update(_aliases(a.get('transcript_id', [])))
                aliases.update(transcripts)
            elif kind in {'gene', 'pseudogene'}:
                genes.update(_aliases(a.get('ID', [])))
                genes.update(_aliases(a.get('gene_id', [])))
                aliases.update(genes)
            locus = loci.setdefault(root, {
                'start': record['start'], 'end': record['end'], 'strand': record['strand'],
                'aliases': set(), 'proteins': set(), 'transcripts': set(), 'genes': set(),
                'parent_proteins': defaultdict(set),
            })
            locus['start'] = min(locus['start'], record['start'])
            locus['end'] = max(locus['end'], record['end'])
            locus['aliases'].update(aliases)
            locus['proteins'].update(proteins)
            locus['transcripts'].update(transcripts)
            locus['genes'].update(genes)
            for transcript in transcripts:
                locus['parent_proteins'][transcript].update(proteins)
    return sorted((loc for loc in loci.values() if loc['proteins']), key=lambda loc: (loc['start'], loc['end'], loc['strand'], sorted(loc['aliases'])))


def _assemble(chromosomes, labels, sources):
    data = {'flank_locus_policy': FLANK_LOCUS_POLICY,
            'genechrom': {}, 'genelocation': {}, 'genelocationt': {},
            'hashparent': {}, 'proteinparent': {}, 'position_aliases': {},
            'position_proteins': {}, 'position_coordinates': {},
            'chrom_labels': labels, 'chrom_sources': sources, 'ambiguous_ids': []}
    occurrences = defaultdict(set)
    for chrom, loci in chromosomes.items():
        for position, locus in enumerate(loci, 1):
            for alias in locus['aliases']:
                occurrences[alias].add((chrom, position))
    ambiguous = {alias for alias, positions in occurrences.items() if len(positions) > 1}
    data['ambiguous_ids'] = sorted(ambiguous)
    for chrom, loci in chromosomes.items():
        positions, reverse, aliases, proteins, coords = {}, {}, {}, {}, {}
        for position, locus in enumerate(loci, 1):
            unique = locus['aliases'] - ambiguous
            candidates = (locus['proteins'] - ambiguous or locus['transcripts'] - ambiguous
                          or locus['genes'] - ambiguous or unique)
            representative = min(candidates, key=lambda value: (_short(value) != value, value)) if candidates else f'__locus__:{chrom}:{position}'
            positions[position] = representative
            aliases[position] = tuple(sorted(locus['aliases']))
            proteins[position] = tuple(sorted(locus['proteins'] - ambiguous))
            coords[position] = (locus['start'], locus['end'], locus['strand'])
            for alias in unique:
                data['genechrom'][alias] = chrom
                reverse[alias] = position
            # Legacy maps are deterministic representatives. All isoforms remain
            # available through position_proteins and position_aliases.
            parent_options = defaultdict(set)
            for transcript, related_proteins in locus['parent_proteins'].items():
                if transcript in ambiguous:
                    continue
                valid_proteins = related_proteins - ambiguous
                if valid_proteins:
                    protein = min(valid_proteins, key=lambda value: (_short(value) != value, value))
                    data['hashparent'][transcript] = protein
                for protein in valid_proteins:
                    parent_options[protein].add(transcript)
            for protein, parents in parent_options.items():
                data['proteinparent'][protein] = min(parents, key=lambda value: (_short(value) != value, value))
        data['genelocation'][chrom] = positions
        data['genelocationt'][chrom] = reverse
        data['position_aliases'][chrom] = aliases
        data['position_proteins'][chrom] = proteins
        data['position_coordinates'][chrom] = coords
    return data


def coding_flank_proteins(locations, targets, flank_n, eligible=None, stop_on=None):
    """Prepare N non-target coding loci on each side, retaining their isoforms.

    Target loci are already in the query pool, so do not consume this additional
    flank budget. RNA-only loci never enter the shared location index. Exact
    aliases resolve targets; a prefix match cannot select a different gene.
    When ``stop_on(gene)`` is true (e.g. an annotated CDS protein omitted from
    the input FASTA), outward extension halts on that side rather than silently
    substituting a more distal gene.
    """
    if flank_n <= 0:
        return []
    targets = set(targets)
    target_positions = defaultdict(set)
    for gene in targets:
        chrom = locations['genechrom'].get(gene)
        pos = locations['genelocationt'].get(chrom, {}).get(gene)
        if pos is not None:
            target_positions[chrom].add(pos)
    proteins = set()
    for chrom, occupied in target_positions.items():
        posmap = locations['genelocation'][chrom]
        for pos in occupied:
            from bisect import bisect_left
            local = locations.get('contig_by_pos', {}).get(chrom, {}).get(pos)
            order = local if local is not None else range(1,len(posmap)+1)
            for step in (-1, 1):
                ring=chrom in locations.get('contig_rings',())
                limit=(len(order)-1)//2 if ring else len(order)
                count=0
                for p in outward(order,offset(locations,chrom,order,pos),step,limit,ring):
                    if p not in occupied:
                        members = locations['position_proteins'][chrom][p]
                        stopped = [g for g in members if stop_on is not None and stop_on(g)]
                        present = [g for g in members if g not in stopped]
                        accepted = [g for g in present if eligible is None or eligible(g)]
                        if accepted:
                            proteins.update(accepted)
                            count += 1
                        if stopped:
                            break
                    if count>=flank_n:break
    return sorted(proteins - targets)


def read_gene_locations(path, format_type='gff3'):
    """Read one annotation; ``format_type`` is retained for API compatibility.

    Attribute syntax is detected on each record. Positions are one-based and
    increase by genomic coordinate, independent of strand and input order.
    """
    path = str(path)
    chromosomes = {chrom: _chrom_loci(records) for chrom, records in _read_records(path).items()}
    return attach(_assemble(chromosomes, {chrom: chrom for chrom in chromosomes},
                     {chrom: {'index': 1, 'path': path} for chrom in chromosomes}), [path])


def read_merged_gene_locations(path, fmt='gff3'):
    """Read comma-separated mixed GFF/GTF files without scaffold collisions.

    Multiple files use internal ``annotationN::scaffold`` chromosome keys.
    ``chrom_labels`` stores the original scaffold names; ``chrom_sources``
    records each source path and its one-based input index. Ambiguous IDs are
    excluded from lookup maps globally and exposed in ``ambiguous_ids``.
    """
    files = [p.strip() for p in str(path).split(',') if p.strip()]
    if not files:
        return _assemble({}, {}, {})
    if len(files) == 1:
        return read_gene_locations(files[0], fmt)
    chromosomes, labels, sources = {}, {}, {}
    for index, filename in enumerate(files, 1):
        for chrom, records in _read_records(filename).items():
            key = f'annotation{index}::{chrom}'
            chromosomes[key] = _chrom_loci(records)
            labels[key] = chrom
            sources[key] = {'index': index, 'path': filename}
    return attach(_assemble(chromosomes, labels, sources), files)
