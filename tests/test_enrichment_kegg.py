import unittest,tempfile,os,json,sys
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from enrichment_kegg import parse_links,complete

class Response:
    status=200
    def __init__(self,data):self.data=data
    def __enter__(self):return self
    def __exit__(self,*a):return False
    def read(self):return self.data

class KeggTests(unittest.TestCase):
    def resource(self):return {'kegg':{'genes':{},'names':{'map00010':'Glycolysis'}}}
    def annotation(self):return {'records':[{'terms':{'KEGGTerm':'ath:A -.;ath:B -.'}}]}
    def test_zero_hit_distinct_from_unqueried(self):
        self.assertEqual(parse_links('ath:A\tpath:ath00010\n',['ath:A','ath:B']),{'ath:A':['map00010'],'ath:B':[]})
    def test_unexpected_response_blocks(self):
        with self.assertRaises(ValueError):parse_links('ath:other\tpath:ath00010',['ath:A'])
    def test_http_error_not_zero(self):
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,{'HGTSTART_ENRICHMENT_OFFLINE':'0'}),patch('enrichment_kegg.urllib.request.urlopen',side_effect=OSError('offline')):
            r=self.resource();v=complete(r,'source',self.annotation(),d)
            self.assertEqual(v['missing'],['ath:A','ath:B']);self.assertEqual(r['kegg']['genes'],{})
    def test_offline_never_queries(self):
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,{'HGTSTART_ENRICHMENT_OFFLINE':'1'}),patch('enrichment_kegg.urllib.request.urlopen') as request:
            v=complete(self.resource(),'source',self.annotation(),d);request.assert_not_called();self.assertEqual(len(v['missing']),2)
    def test_success_cache_reuse_no_new_request(self):
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,{'HGTSTART_ENRICHMENT_OFFLINE':'0'}),patch('enrichment_kegg.time.sleep'),patch('enrichment_kegg.urllib.request.urlopen',return_value=Response(b'ath:A\tpath:ath00010\n')) as request:
            v=complete(self.resource(),'source',self.annotation(),d);self.assertEqual(v['missing'],[]);self.assertEqual(request.call_count,1)
            second=complete(self.resource(),'source',self.annotation(),d);self.assertEqual(request.call_count,1);self.assertEqual(len(second['requests']),1)
    def test_changed_cache_rejected(self):
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,{'HGTSTART_ENRICHMENT_OFFLINE':'1'}):
            complete(self.resource(),'source',self.annotation(),d);p=Path(d)/'kegg_cache.json';v=json.loads(p.read_text());v['mapping']['genes']['ath:A']=[];p.write_text(json.dumps(v))
            with self.assertRaisesRegex(ValueError,'checksum'):complete(self.resource(),'source',self.annotation(),d)

if __name__=='__main__':unittest.main()
