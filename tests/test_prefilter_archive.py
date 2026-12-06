import csv
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import early_prefilter
import prefilter_archive as archive


class ArchiveTests(unittest.TestCase):
    def test_exact_scores_order_and_duplicate_channels(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work)
            rep = 'n__0@@11'
            base = str(path / rep)
            raw = '>n_1@@12\n Score = 80.0 bits (1),  Expect = 1e-32,\n>n_1@@12\n Score = 5 bits (1),  Expect = 0.02,\n'
            for suffix in ('_2refseq_hmm','_2refseq_ex'):
                Path(base + suffix).write_text(raw)
            dest = path/'blastdir'
            archive.save(dest,base,rep,None,True,False)
            paths = archive.read(dest, rep)
            self.assertEqual(len(paths),1)
            self.assertEqual(list(early_prefilter.hit_rows(paths[0])),
                             list(early_prefilter.hit_rows(base+'_2refseq_hmm')))
            rec = json.loads((dest/(rep+'.json')).read_text())
            self.assertEqual(len(rec['aliases']),1)
            paths[0].write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError,'checksum'):
                archive.read(dest, rep)

    def test_query_map_full_titles_and_species_with_repeated_accessions(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work)
            qid = path/'qid'
            records = []
            for i, species in enumerate(('one','two')):
                fasta = path/(species+'.faa')
                fasta.write_text(f'>same.1 protein with spaces from {species}\nMPEP\n')
                records.append(f'n__{i}@@{i+1}\tlong-{species}\tsame.1\t{fasta}\tsame.1\tMULTI\tHOG\tNA\tNA\tTARGET\n')
            qid.write_text(''.join(records))
            dest = path/'archive'
            archive.publish_queries(qid,dest)
            with gzip.open(dest/'Query_sequences_id.txt.gz','rb') as stream:
                self.assertEqual(stream.read(),qid.read_bytes())
            with gzip.open(dest/'query-headers.tsv.gz','rt') as stream:
                rows = list(csv.DictReader(stream,delimiter='\t'))
            self.assertEqual([r['query'] for r in rows],['n__0@@1','n__1@@2'])
            self.assertEqual([r['fasta_title'].split()[-1] for r in rows],['one','two'])

    def test_delta_gate_is_independent_of_ai(self):
        from unittest.mock import patch
        parent = {'11':'20','12':'20','13':'30','20':'1','30':'1','1':'1'}
        rank = {'11':'species','12':'species','13':'species','20':'genus','30':'genus'}
        with tempfile.TemporaryDirectory() as work:
            hits = Path(work)/'raw'
            hits.write_text('>q@@12\n Score = 50 bits, Expect = 1e-8,\n>t@@13\n Score = 70 bits, Expect = 1e-12,\n')
            with patch('math.log10', side_effect=AssertionError('unexpected AI calculation')):
                d = early_prefilter.evaluate('x@@11',[hits],'11',(parent,rank,{}),[10,500,80],
                                             'genus','20',-1,(3,0))
            self.assertEqual(d['decision'],'pass')
            self.assertEqual(d['levels'][0]['AI_low'],'NA')
            self.assertEqual(d['levels'][0]['balanced']['DELTA_3'],20)
