import unittest,importlib.util,importlib.machinery,tempfile,csv,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
loader=importlib.machinery.SourceFileLoader('plot_points_visualization',str(ROOT/'blocks/visualization'));spec=importlib.util.spec_from_loader(loader.name,loader);v=importlib.util.module_from_spec(spec);loader.exec_module(v)
class Points(unittest.TestCase):
 def test_nonfinite_identity_alignment(self):
  with tempfile.TemporaryDirectory() as td:
   p=Path(td)/'Compare';p.mkdir();f=p/'gene_features.tsv';f.write_text('gene_id\ttype\tx\np1\tcore\tnan\np2\tcore\t3\np3\tcore\t5\n')
   d=v._load_compare(str(f));self.assertEqual(d.units['x']['core'],['p2','p3']);self.assertEqual([x['sample_id'] for x in d.points['x']['core']],['p2','p3'])
   svg,h,r=v._multi_violin(d,['x'],'Fixture',td,'fixture',ncols=1)
   with (Path(td)/'fixture.points.tsv').open() as handle:
    rows=list(csv.DictReader(handle,delimiter='\t'))
   self.assertEqual([r['sample_id'] for r in rows],['p2','p3']);self.assertEqual([float(r['value']) for r in rows],[3,5])
   block=v._figure_block('fixture',svg,'fixture.pdf',h,r,'fixture.source.xls');self.assertIn('Download plot data (TSV)',block);self.assertIn('<details class="figure-notes">',block);self.assertNotIn(' open',block)
 def test_mmsh_preserves_all_query_associations(self):
  with tempfile.TemporaryDirectory() as td:
   p=Path(td)/'mmsh.tsv';p.write_text('gene_id\tmmsh_name\tx\np1\tref1\t4\np2\tref1\t4\np3\tref2\t8\n');d=v._load_mmsh(str(p))
   self.assertEqual(d['x']['MMSH'],[4,8]);self.assertEqual(d.points['x']['MMSH'][0]['associated_queries'],['p1','p2'])
 def test_intron_mean_has_constituent_records(self):
  with tempfile.TemporaryDirectory() as td:
   p=Path(td)/'Intron';p.mkdir();(p/'a.intron_feature.tsv').write_text('intron_id\tprotein_id\ttype\tlength\ni1\tp1\tcore\t10\ni2\tp1\tcore\t30\ni3\tp1\tcore\tNA\n')
   d=v._load_intron_raw(td);self.assertEqual(d['length']['core'],[20]);r=d.points['length']['core'][0];self.assertEqual(r['input_values'],[10,30]);self.assertEqual(r['input_record_ids'],['i1','i2']);self.assertEqual(r['aggregation'],'mean_per_protein')
if __name__=='__main__':unittest.main()
