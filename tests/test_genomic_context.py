"""Physical-locus parser regression tests for flank decisions."""
import importlib.util
from pathlib import Path
import tempfile
import unittest


MODULE_PATH = Path(__file__).resolve().parents[1] / 'lib' / 'genomic_context.py'
SPEC = importlib.util.spec_from_file_location('genomic_context', MODULE_PATH)
context = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(context)


def row(chrom, kind, start, end, attrs):
    return f'{chrom}\ttest\t{kind}\t{start}\t{end}\t.\t+\t.\t{attrs}\n'


class GenomicContextTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def parse(self, lines, name='a.gff'):
        path = Path(self.tmp.name) / name
        path.write_text(''.join(lines))
        return context.read_gene_locations(path)

    def test_unsorted_isoforms_count_one_physical_gene(self):
        data = self.parse([
            row('chr1', 'CDS', 320, 330, 'ID=cds2;Parent=transcript:t2;protein_id=p2'),
            row('chr1', 'mRNA', 300, 390, 'ID=transcript:t2;Parent=gene:g2'),
            row('chr1', 'gene', 300, 400, 'ID=gene:g2'),
            row('chr1', 'mRNA', 310, 395, 'ID=transcript:t3;Parent=gene:g2'),
            row('chr1', 'CDS', 350, 360, 'Parent=transcript:t3;protein_id=p3'),
            row('chr1', 'gene', 100, 200, 'ID=g1'),
            row('chr1', 'exon', 320, 325, 'ID=ex1;Parent=transcript:t2'),
        ])
        self.assertEqual(len(data['genelocation']['chr1']), 1)
        self.assertNotIn('g1', data['genechrom'])
        self.assertEqual(data['genelocationt']['chr1']['p2'], 1)
        self.assertEqual(data['genelocationt']['chr1']['p3'], 1)
        self.assertEqual(data['genelocationt']['chr1']['t2'], 1)
        self.assertEqual(data['genelocationt']['chr1']['gene:g2'], 1)
        self.assertNotIn('ex1', data['genechrom'])
        self.assertEqual(set(data['position_proteins']['chr1'][1]), {'p2', 'p3'})

    def test_gtf_cds_only_isoforms(self):
        data = self.parse([
            row('scaf', 'CDS', 100, 120, 'gene_id "g1"; transcript_id "t1"; protein_id "p1";'),
            row('scaf', 'CDS', 200, 230, 'gene_id "g1"; transcript_id "t1"; protein_id "p1";'),
            row('scaf', 'CDS', 150, 220, 'gene_id "g1"; transcript_id "t2"; protein_id "p2";'),
            row('scaf', 'CDS', 500, 530, 'gene_id "g2"; transcript_id "t3"; protein_id "p3";'),
        ])
        self.assertEqual(len(data['genelocation']['scaf']), 2)
        self.assertEqual(data['genelocationt']['scaf']['p1'], data['genelocationt']['scaf']['p2'])
        self.assertEqual(data['hashparent']['t1'], 'p1')
        self.assertEqual(data['hashparent']['t2'], 'p2')
        self.assertEqual(data['proteinparent']['p2'], 't2')

    def test_standalone_mrna_and_transcript_id_fallback(self):
        data = self.parse([
            row('s', 'CDS', 55, 70, 'protein_id=P;transcript_id=T'),
            row('s', 'mRNA', 40, 90, 'transcript_id=T'),
            row('s', 'transcript', 200, 230, 'ID=T2'),
        ])
        self.assertEqual(len(data['genelocation']['s']), 1)
        self.assertNotIn('T2', data['genechrom'])
        self.assertEqual(data['genelocationt']['s']['P'], 1)
        self.assertEqual(data['genelocationt']['s']['T'], 1)

    def test_cds_parent_only_segments_are_one_gene(self):
        data = self.parse([
            row('s', 'CDS', 10, 20, 'ID=segment1;Parent=T;protein_id=P'),
            row('s', 'CDS', 40, 50, 'ID=segment2;Parent=T;protein_id=P'),
        ])
        self.assertEqual(len(data['genelocation']['s']), 1)
        self.assertEqual(data['genelocationt']['s']['T'], 1)

    def test_multiparent_cds_does_not_merge_distinct_genes(self):
        data = self.parse([
            row('s', 'gene', 10, 100, 'ID=g1'),
            row('s', 'gene', 90, 200, 'ID=g2'),
            row('s', 'mRNA', 10, 100, 'ID=t1;Parent=g1'),
            row('s', 'mRNA', 90, 200, 'ID=t2;Parent=g2'),
            row('s', 'CDS', 90, 100, 'Parent=t1,t2;protein_id=shared'),
        ])
        self.assertEqual(len(data['genelocation']['s']), 2)
        self.assertNotIn('shared', data['genechrom'])
        self.assertIn('shared', data['ambiguous_ids'])
        self.assertEqual(data['genelocationt']['s']['t1'], 1)
        self.assertEqual(data['genelocationt']['s']['t2'], 2)

    def test_multifile_chromosomes_and_ambiguous_ids(self):
        a = Path(self.tmp.name) / 'a.gff'
        b = Path(self.tmp.name) / 'b.gtf'
        a.write_text(row('chr1', 'CDS', 10, 50, 'gene_id=dup;protein_id=p1') + row('chr1', 'CDS', 90, 120, 'gene_id=onlyA;protein_id=pA'))
        b.write_text(row('chr1', 'CDS', 10, 50, 'gene_id "dup"; protein_id "p2";') + row('chr1', 'CDS', 90, 120, 'gene_id "onlyB"; protein_id "pB";'))
        data = context.read_merged_gene_locations(f'{a},{b}')
        self.assertEqual(len(data['genelocation']), 2)
        self.assertNotIn('dup', data['genechrom'])
        self.assertNotEqual(data['genechrom']['onlyA'], data['genechrom']['onlyB'])
        self.assertEqual(set(data['chrom_labels'].values()), {'chr1'})
        self.assertEqual(data['chrom_sources']['annotation2::chr1']['index'], 2)

    def test_same_id_across_scaffolds_is_ambiguous(self):
        data = self.parse([row('a', 'CDS', 1, 10, 'gene_id=g;protein_id=p1'), row('b', 'CDS', 1, 10, 'gene_id=g;protein_id=p2')])
        self.assertNotIn('g', data['genechrom'])
        self.assertEqual(data['ambiguous_ids'], ['g'])

    def test_noncoding_genes_and_exons_do_not_count(self):
        data = self.parse([
            row('s', 'gene', 1, 10, 'ID=nc'),
            row('s', 'tRNA', 1, 10, 'ID=trna;Parent=nc'),
            row('s', 'exon', 1, 5, 'Parent=trna'),
            row('s', 'exon', 6, 10, 'Parent=trna'),
        ])
        self.assertEqual(data['genelocation']['s'], {})

    def test_noncoding_feature_type_variants(self):
        data = self.parse([
            row('s', 'ncRNA_gene', 1, 10, 'ID=g'),
            row('s', 'lnc_RNA', 1, 10, 'ID=t;Parent=g'),
            row('s', 'pseudogenic_tRNA', 30, 40, 'ID=standalone'),
        ])
        self.assertEqual(data['genelocation']['s'], {})
        self.assertNotIn('t', data['genechrom'])

    def test_transcript_gene_association_can_come_from_cds(self):
        data = self.parse([
            row('s', 'mRNA', 1, 10, 'ID=t1'),
            row('s', 'mRNA', 1, 20, 'ID=t2'),
            row('s', 'CDS', 1, 10, 'Parent=t1;gene_id=g;protein_id=p1'),
            row('s', 'CDS', 1, 20, 'Parent=t2;gene_id=g;protein_id=p2'),
        ])
        self.assertEqual(len(data['genelocation']['s']), 1)

    def test_cds_protein_only_segments(self):
        data = self.parse([
            row('s', 'CDS', 1, 10, 'ID=part1;protein_id=p'),
            row('s', 'CDS', 20, 30, 'ID=part2;protein_id=p'),
        ])
        self.assertEqual(len(data['genelocation']['s']), 1)

    def test_embedded_fasta_and_escaped_identifier(self):
        data = self.parse([row('s', 'gene', 1, 10, 'ID=a%2Cb'), row('s', 'CDS', 1, 10, 'Parent=a%2Cb;protein_id=p'), '##FASTA\n', '>s\n', 'ACTG\n'])
        self.assertEqual(data['genelocationt']['s']['a,b'], data['genelocationt']['s']['p'])
        self.assertEqual(data['genelocation']['s'][1], 'p')

    def test_invalid_coordinates_and_cycles_fail_clearly(self):
        with self.assertRaisesRegex(ValueError, 'coordinates'):
            self.parse([row('s', 'CDS', 0, 10, 'gene_id=g;protein_id=p')])
        with self.assertRaisesRegex(ValueError, 'cyclic'):
            self.parse([row('s', 'mRNA', 1, 10, 'ID=t1;Parent=t2'), row('s', 'mRNA', 1, 10, 'ID=t2;Parent=t1')])


if __name__ == '__main__':
    unittest.main()
