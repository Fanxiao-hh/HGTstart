"""Check one-entry-per-line input lists for sequence, genome, annotation and taxonomy arguments."""
import tempfile
import unittest
from types import SimpleNamespace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
import sys
sys.path.insert(0, str(ROOT / 'lib'))
from fixformat import expand_list_files


class ListFileExpansionTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.w = Path(self.temp.name)
        self.faa = self.w / 'sp1.faa'; self.faa.write_text('>seq1\nMAAA\n')
        self.gff = self.w / 'sp1.gff'; self.gff.write_text('chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1\n')
        # List files contain one absolute path or taxid per line.
        self.peplist = self.w / 'peplist_1'
        self.peplist.write_text('%s\n%s\n' % (self.faa, self.w / 'sp2.faa'))
        self.gfflist = self.w / 'gfflist_1'
        self.gfflist.write_text('%s\n%s\n' % (self.gff, self.w / 'sp2.gff'))
        self.taxlist = self.w / 'taxlist_1'
        self.taxlist.write_text('571949\n5807\n')

    def args(self, **kw):
        base = {'fl': None, 'gnm': None, 'gff3': None, 'gtf': None, 'gff': None, 'id': None}
        base.update(kw)
        return SimpleNamespace(**base)

    def test_peplist_and_gfflist_and_taxlist_expand(self):
        a = self.args(fl=str(self.peplist), gff=str(self.gfflist), id=str(self.taxlist))
        expand_list_files(a)
        self.assertEqual(a.fl.split(','), [str(self.faa), str(self.w / 'sp2.faa')])
        self.assertEqual(a.gff.split(','), [str(self.gff), str(self.w / 'sp2.gff')])
        self.assertEqual(a.id.split(','), ['571949', '5807'])

    def test_single_data_files_not_expanded(self):
        a = self.args(fl=str(self.faa), gff=str(self.gff), id='571949')
        expand_list_files(a)
        self.assertEqual(a.fl, str(self.faa))
        self.assertEqual(a.gff, str(self.gff))
        self.assertEqual(a.id, '571949')

    def test_comma_lists_left_alone(self):
        a = self.args(fl='a.faa,b.faa', id='1,2')
        expand_list_files(a)
        self.assertEqual(a.fl, 'a.faa,b.faa')
        self.assertEqual(a.id, '1,2')

    def test_nonstandard_pep_not_treated_as_list(self):
        # A plain sequence without a FASTA header is not a path list.
        odd = self.w / 'odd.faa'; odd.write_text('MAAAAKKKK\n')
        a = self.args(fl=str(odd))
        expand_list_files(a)
        self.assertEqual(a.fl, str(odd))

    def test_gnm_list_expands(self):
        fnalist = self.w / 'fnalist_1'
        fnalist.write_text('/x/1.fna\n/x/2.fna\n')
        a = self.args(gnm=str(fnalist))
        expand_list_files(a)
        self.assertEqual(a.gnm.split(','), ['/x/1.fna', '/x/2.fna'])

    def test_single_line_comma_list_files(self):
        # Test single-line lists with comma-separated entries.
        one_pep = self.w / 'peplist_one'
        one_pep.write_text('%s,%s\n' % (self.faa, self.w / 'sp2.faa'))
        one_tax = self.w / 'taxlist_one'
        one_tax.write_text('1330330,160798,1495039\n')
        a = self.args(fl=str(one_pep), id=str(one_tax))
        expand_list_files(a)
        self.assertEqual(a.fl.split(','), [str(self.faa), str(self.w / 'sp2.faa')])
        self.assertEqual(a.id.split(','), ['1330330', '160798', '1495039'])


if __name__ == '__main__':
    unittest.main(verbosity=2)
