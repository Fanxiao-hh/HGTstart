import unittest,tempfile,json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from functional_enrichment import bh,term_mapper,analyze,sha

class EnrichmentTests(unittest.TestCase):
    def resources(self):
        return dict(go={'GO:0000001':dict(name='child',namespace='biological_process',parents=['GO:0000002'],alt=['GO:9999999']),
                        'GO:0000002':dict(name='parent',namespace='biological_process',parents=[],alt=[])},
                    egg=dict(groups={'KOG0001':dict(categories=['G'],name='a')},categories={'G':'Carbohydrate metabolism'}),
                    kegg=dict(genes={'ath:A':['map00010'],'ath:B':[]},names={'map00010':'Glycolysis'}))
    def test_bh_all_terms_not_only_hits(self):
        self.assertEqual(bh([.01,.04,.03,1]),[.04,.05333333333333334,.05333333333333334,1.])
        self.assertEqual(bh([]),[])
    def test_alias_ancestor_and_exact_egg_mapping(self):
        convert,labels=term_mapper(self.resources())
        terms,gaps=convert(dict(GOTerm='GO:9999999 P:child',EGGNOGTerm='KOG0001 Eukaryota;ENOG123 Other',KEGGTerm='ath:A -.'))
        self.assertEqual(terms['GO_BP'],{'GO:0000001','GO:0000002'})
        self.assertEqual(terms['eggNOG'],{'G'});self.assertEqual(gaps['eggNOG'],['ENOG123'])
        self.assertEqual(terms['KEGG'],{'map00010'})
    def test_unqueried_is_not_no_pathway(self):
        convert,_=term_mapper(self.resources())
        _,a=convert({'KEGGTerm':'ath:B -.'});_,b=convert({'KEGGTerm':'ath:UNKNOWN -.'})
        self.assertNotIn('KEGG',a);self.assertIn('KEGG',b)
    def fixture(self,p):
        resource=p/'resources';resource.mkdir();s=p/'work';s.mkdir();(s/'Compare').mkdir();(s/'Functional_enrichment/annotation').mkdir(parents=True)
        for key,name in [('go','go.json'),('egg','eggnog_categories.json'),('kegg','kegg_pathways.json')]:
            (resource/name).write_text(json.dumps(self.resources()[key]))
        (resource/'resources.json').write_text(json.dumps({'files':{f.name:sha(f) for f in resource.glob('*.json')}}))
        (s/'HGTids.txt').write_text('h1\nh1iso\nh2\nsharedh\n')
        (s/'COREids.txt').write_text('c1\nc2\nsharedc\n')
        (s/'Compare/protein_loci.tsv').write_text('protein_id\tlocus\nh1\tL1\nh1iso\tL1\nh2\tL2\nc1\tL3\nc2\tL4\nsharedh\tL5\nsharedc\tL5\n')
        query=s/'Functional_enrichment/annotation/queries.faa';query.write_text('>x\nAAAA\n')
        hits=query.with_name('hits.tsv');hits.write_text('')
        records=[]
        for q in ['h1','h1iso','h2','sharedh','c1','c2','sharedc']:
            records.append(dict(query=q,sequence_sha256='test',status='no_hit' if q=='c2' else 'mapped_hit',hit={'accession':'A'},
                                terms={'GOTerm':'NA' if q=='c2' else 'GO:0000001 P:child','EGGNOGTerm':'NA','KEGGTerm':'NA'}))
        report=dict(status='DONE',records=records,query=dict(path=str(query),sha256=sha(query)),hits=dict(path=str(hits),sha256=sha(hits)))
        (query.parent/'annotation_report.json').write_text(json.dumps(report));return s,resource
    def test_loci_shared_and_missing_denominators(self):
        with tempfile.TemporaryDirectory() as d:
            s,r=self.fixture(Path(d));v=analyze(s,r)
            self.assertEqual(v['cohort_loci'],{'HGT':2,'CORE':2});self.assertEqual(v['shared_loci_excluded'],['L5'])
            row=v['tests']['GO_BP'][0];self.assertEqual((row['hgt_count'],row['core_count'],row['hgt_total'],row['core_total']),(2,1,2,1))
            self.assertEqual(row['q_value'],1.)
            self.assertEqual(row['core_all_loci'],2)
    def test_partial_kegg_dictionary_blocks_namespace(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as d, patch.dict('os.environ',{'HGTSTART_ENRICHMENT_OFFLINE':'1'}):
            s,r=self.fixture(Path(d));p=s/'Functional_enrichment/annotation/annotation_report.json';v=json.loads(p.read_text())
            for row in v['records']:row['terms']['KEGGTerm']='ath:A -.'
            v['records'][0]['terms']['KEGGTerm']='ath:UNKNOWN -.';p.write_text(json.dumps(v))
            result=analyze(s,r)
            self.assertEqual(result['namespace_status']['KEGG'],'UNAVAILABLE_INCOMPLETE_PATHWAY_MAPPING')
            self.assertEqual(result['tests']['KEGG'],[])
            self.assertGreater(len(result['tests']['GO_BP']),0)
    def test_changed_hits_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            s,r=self.fixture(Path(d));(s/'Functional_enrichment/annotation/hits.tsv').write_text('changed')
            with self.assertRaisesRegex(ValueError,'Changed annotation hits'):analyze(s,r)
    def test_changed_resource_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            s,r=self.fixture(Path(d));(r/'go.json').write_text('{}')
            with self.assertRaisesRegex(ValueError,'Changed enrichment resource'):analyze(s,r)
    def test_missing_locus_blocks_protein_substitution(self):
        with tempfile.TemporaryDirectory() as d:
            s,r=self.fixture(Path(d));p=s/'Compare/protein_loci.tsv';p.write_text(p.read_text().replace('h1iso\tL1\n',''))
            with self.assertRaisesRegex(ValueError,'Missing physical-locus'):analyze(s,r)

if __name__=='__main__':unittest.main()
