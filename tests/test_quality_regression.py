import hashlib
import importlib.machinery
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
import protein_quality as pq
import caller_steps as cs
import round1_pool as rp
import run_status as status
import flank_votes
import evidence_flanks

class QualityRegression(unittest.TestCase):
    def test_real_five_aa_query_and_boundary(self):
        actual='MNPKS'
        self.assertEqual(hashlib.sha256(actual.encode()).hexdigest(),'681b5b266bdf779f2773b0a4a52c40d0809de1501b8f15007f60c2540f97a5ae')
        self.assertIsNotNone(pq.reason(actual))
        self.assertIsNotNone(pq.reason('M'*39))
        self.assertIsNotNone(pq.reason('M'*39+'*'))
        self.assertIsNone(pq.reason('M'*40))
        self.assertIsNone(pq.reason('ACGT'*10,homopolymer=True))

    def test_last_resort_filter_rejects_short_when_selector_is_mocked(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);p=root/'proteins.faa';p.write_text('>target\n'+'MK'*20+'\n>short\nMNPKS\n>farther\n'+'ML'*20+'\n')
            args=SimpleNamespace(fls=[str(p)],target='target',clust='hog',workdir=td)
            before=p.read_bytes()
            with patch.object(cs,'collect_flanking_gene_ids',return_value=['short']) as neighbors:
                rows,targets,roles=cs.select_multi_queries(args)
            self.assertEqual([r[0] for r in rows],['target'])
            self.assertEqual(targets,['target']);self.assertEqual(p.read_bytes(),before)
            audit=json.loads((root/'query_quality.json').read_text())
            self.assertEqual(audit['excluded'][0]['role'],'FLANKING')
            self.assertEqual(audit['excluded'][0]['id'],'short')
            neighbors.assert_called_once()

    def test_real_233_threonine_pool_is_unassessed_not_empty_search(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'round2.faa';raw=('>n_20261031074000000037@@423536\n'+'T'*233+'\n').encode();p.write_bytes(raw)
            result=pq.filter_pool(p,0,['query'])
            self.assertEqual(result['status'],'unassessed')
            self.assertEqual(result['excluded'][0]['reason'],'homopolymer_uninformative')
            self.assertEqual(pq.validate_pool(p,0,'query'),result)
            self.assertEqual((p.parent/'round2.unfiltered.faa').read_bytes(),raw)
            self.assertFalse((p.parent/'round2.empty.json').exists())
            p.write_text('>tampered\nML\n')
            with self.assertRaises((AssertionError,ValueError)):pq.validate_pool(p,0,'query')

    def test_mixed_pool_keeps_informative_sequence_and_audits_removal(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'round2.faa';p.write_text('>bad\n'+'T'*233+'\n>good\n'+'MKTW'*20+'\n')
            r=pq.filter_pool(p,2,['q']);self.assertEqual(r['status'],'filtered')
            self.assertEqual(pq.fasta_records(p),[('good','MKTW'*20)])
            self.assertEqual(pq.validate_pool(p,2,'q'),r)
            with self.assertRaises((AssertionError,ValueError)):pq.validate_pool(p,3,'q')

    def test_native_index_failure_keeps_command_and_exit_code(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'round2.faa';p.write_text('>q\n'+'MKW'*20+'\n')
            fake=SimpleNamespace(find_tool=lambda name:'/bundled/diamond')
            with patch.object(importlib.machinery.SourceFileLoader,'load_module',return_value=fake),patch.object(cs,'run',side_effect=SystemExit(9)):
                with self.assertRaisesRegex(RuntimeError,'exit=9.*makedb'):
                    rp.build_round2(str(p),threads=8)

    def test_annotation_partial_output_preserves_raw_and_existing_output(self):
        mod=importlib.machinery.SourceFileLoader('annotate_quality_test',str(ROOT/'blocks/annotate')).load_module()
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);faa=root/'q.fa';db=root/'db';out=root/'hog.tsv'
            faa.write_text('>one\n'+'MKW'*20+'\n>two\n'+'MRV'*20+'\n');db.touch();out.write_text('old evidence\n')
            def fake(fasta,database,raw,threads):Path(raw).write_text('qseqid\thogid\none\tHOG:1\n')
            with patch.object(mod,'run_omamer',side_effect=fake),patch.object(sys,'argv',['annotate','-i',str(faa),'-d',str(db),'-o',str(out)]):
                with self.assertRaisesRegex(RuntimeError,'Incomplete/duplicate OMAmer output'):mod.main()
            self.assertEqual(out.read_text(),'old evidence\n');self.assertEqual(len(list(root.glob('hog.tsv.omamer.out.*'))),1)

    def test_vote_distinguishes_quality_exclusion_from_successful_zero_hits(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);(root/'q_2refseq_merged').touch()
            ordinary=flank_votes.merged_vote(root,'q','10',lambda t:t)
            self.assertEqual(ordinary['bits'],0)
            (root/'q_2refseq_quality.json').write_text(json.dumps(dict(status='unassessed',reason='homopolymer_uninformative')))
            quality=flank_votes.merged_vote(root,'q','10',lambda t:t)
            self.assertIsNone(quality['bits']);self.assertEqual(quality['status'],'unassessed')

    def test_unassessed_locus_stops_outward_replacement(self):
        loc={'genelocation':{'c':{1:None,2:None,3:None,4:None,5:None}}}
        contexts={'gene':dict(chrom='c',block_start=3,block_end=3,block_genes=1,reasons=[])}
        seen=[]
        def state(chrom,pos):seen.append(pos);return 'unassessed' if pos==2 else 'hit'
        evidence_flanks.select_flanks(loc,contexts,1,state,lambda rows:None)
        self.assertNotIn(1,seen);self.assertEqual(contexts['gene']['flank_assessment'],'unassessed')
        self.assertEqual(contexts['gene']['up_positions'],[])

    def test_failed_status_is_visible_and_started_is_not_assumed_running(self):
        with tempfile.TemporaryDirectory() as td:
            args=SimpleNamespace(workdir=td,step='0',case_id=0,step0_part='44')
            @status.tracked
            def fail(args,mode):raise RuntimeError('actual native failure')
            with self.assertRaises(RuntimeError):fail(args,'multiseqs')
            result=status.report(td);self.assertEqual(result['status'],'blocked')
            self.assertIn('actual native failure',result['errors'][0]['error'])
            self.assertTrue(Path(result['errors'][0]['traceback']).is_file())
            p=next((Path(td)/'logs/hgtstart_status').glob('*.json'));r=json.loads(p.read_text());r['status']='started';p.write_text(json.dumps(r))
            result=status.report(td);self.assertEqual(result['status'],'incomplete')
            self.assertEqual(len(result['started_attempts_activity_unverified']),1)

if __name__=='__main__':unittest.main()
