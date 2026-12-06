
import json,sqlite3,sys,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'lib'),str(ROOT/'tests')]
import caller_steps as cs
import genomic_context as gc
import protein_quality as pq
import deferred_flanks as df
import evidence_flanks as ef
import test_flank_filter as ff

class ShortFlankExtension(unittest.TestCase):
    def fixture(self,td,short=(2,4),target='p3',n=1):
        root=Path(td);faa=root/'p.faa';gff=root/'p.gff'
        names=['p1','NP_001336532.1','p3','p4','p5','p6','p7']
        faa.write_text(''.join('>'+p+'\n'+('MNPKS' if i in short else 'MKTW'*10)+'\n' for i,p in enumerate(names,1)))
        gff.write_text(''.join(f'c\t.\tCDS\t{i*200}\t{i*200+150}\t.\t+\t0\tID=cds{i};protein_id={p}\n' for i,p in enumerate(names,1)))
        a=SimpleNamespace(fls=[str(faa)],target=target,clust='hog',workdir=td,flank_n=n,gff3=str(gff),gtf=None,gff=None)
        return a,faa,gff

    def test_real_five_aa_both_sides_replaced_and_not_in_query_fasta(self):
        with tempfile.TemporaryDirectory() as td:
            a,f,g=self.fixture(td);original=(f.read_bytes(),g.read_bytes())
            rows,targets,roles=cs.select_multi_queries(a)
            self.assertEqual({x[0] for x in rows},{'p3','p1','p5'})
            self.assertEqual(targets,['p3']);self.assertEqual(roles,{'p3':'TARGET','p1':'FLANKING','p5':'FLANKING'})
            self.assertTrue(all(len(x[1])>=40 for x in rows))
            audit=json.loads((Path(td)/'flank_quality_selection.json').read_text())
            self.assertEqual({x['id'] for x in audit['excluded']},{'NP_001336532.1','p4'})
            self.assertTrue(all(not x['counts_as_flank'] for x in audit['excluded']))
            self.assertEqual(original,(f.read_bytes(),g.read_bytes()))

    def test_consecutive_short_and_n2(self):
        with tempfile.TemporaryDirectory() as td:
            a,_,_=self.fixture(td,short=(2,4,5),n=2)
            rows,_,_=cs.select_multi_queries(a)
            self.assertEqual({x[0] for x in rows},{'p1','p3','p6','p7'})

    def test_boundaries_never_cross_contig(self):
        with tempfile.TemporaryDirectory() as td:
            a,f,g=self.fixture(td,short=(2,4,5,6,7))
            g.write_text(g.read_text()+'other\t.\tCDS\t1\t150\t.\t+\t0\tID=z;protein_id=z\n')
            with f.open('a') as out:out.write('>z\n'+'MKTW'*10+'\n')
            rows,_,_=cs.select_multi_queries(a)
            self.assertEqual({x[0] for x in rows},{'p1','p3'})

    def test_good_isoform_keeps_locus_one_slot(self):
        loc={'genechrom':{'target':'c'},'genelocationt':{'c':{'target':2}},'genelocation':{'c':{1:'left',2:'target',3:'right',4:'far'}},'position_proteins':{'c':{1:('left',),2:('target',),3:('short','good'),4:('far',)}}}
        self.assertEqual(gc.coding_flank_proteins(loc,['target'],1,lambda g:g!='short'),['good','left'])

    def test_missing_sequence_not_silently_excluded(self):
        with tempfile.TemporaryDirectory() as td:
            a,f,_=self.fixture(td);f.write_text(f.read_text().replace('>NP_001336532.1\nMNPKS\n',''))
            rows,_,roles=cs.select_multi_queries(a)
            # Upstream missing NP_001336532.1 halts outward substitution (p1 is NOT substituted),
            # while downstream short p4 is still replaced by p5, and missing ID is explicitly audited.
            self.assertEqual({x[0] for x in rows},{'p3','p5'})
            self.assertEqual(roles,{'p3':'TARGET','p5':'FLANKING'})
            audit=json.loads((Path(td)/'flank_quality_selection.json').read_text())
            self.assertEqual([x['id'] for x in audit['missing']],['NP_001336532.1'])
            self.assertIsNone(audit['missing'][0]['counts_as_flank'])

    def test_length39_40_and_terminal_stop(self):
        with tempfile.TemporaryDirectory() as td:
            f=Path(td)/'p.faa';f.write_text('>a\n'+'M'*39+'*\n>b\n'+'M'*40+'*\n')
            q=pq.FlankEligibility();self.assertEqual(q.select(f,['a','b']),['b'])
            with self.assertRaisesRegex(ValueError,'Missing requested'):q.select(f,['missing'])

    def test_deferred_index_uses_replacement_members(self):
        with tempfile.TemporaryDirectory() as td:
            a,f,_=self.fixture(td);rows,_,roles=cs.select_multi_queries(a)
            qrows=[[p+'@@1','',p,str(f),'','','','','',roles[p]] for p,_,_ in rows]
            calls={p+'@@1':dict(reason='same') for p,_,_ in rows if roles[p]=='FLANKING'}
            self.assertTrue(df.prepare(a,qrows,calls))
            with sqlite3.connect(Path(td)/df.INDEX) as db:
                sites=json.loads(db.execute('select sites from targets').fetchone()[0])
            self.assertEqual(sites,[['p1@@1'],['p5@@1']])

    def test_final_filter_replaces_short_even_if_cached_hit_exists(self):
        kept,_,flanks,_=ff.FlankFilterTests().run_filter(7,{4},1,short_positions=(3,5))
        self.assertEqual(kept,{'p4'})
        self.assertTrue(flanks['p4']['UP1'].endswith('(p2)'))
        self.assertTrue(flanks['p4']['DOWN1'].endswith('(p6)'))

    def test_final_filter_boundary_insufficient_not_pass(self):
        kept,_,_,audit=ff.FlankFilterTests().run_filter(5,{3},1,short_positions=(1,2))
        self.assertEqual(kept,set())
        self.assertTrue(any('insufficient_upstream_hit_genes' in x['reasons'] for x in audit))

    def test_unknown_failure_is_not_short_exclusion(self):
        loc={'genelocation':{'c':{1:None,2:None,3:None}}}
        contexts={'p':dict(chrom='c',block_start=2,block_end=2,block_genes=1,reasons=[])}
        with self.assertRaisesRegex(RuntimeError,'complete evidence'):
            ef.select_flanks(loc,contexts,1,lambda c,p:'unknown',lambda x:None)

if __name__=='__main__':unittest.main()
