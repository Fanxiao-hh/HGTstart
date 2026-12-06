import gzip
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
import contig_flanks, prefilter_flanks as pf
from genomic_context import read_gene_locations, read_merged_gene_locations, coding_flank_proteins
from hgt_context_filter import candidate_context
from evidence_flanks import select_flanks

class ContigFlanks(unittest.TestCase):
    def setUp(self):
        td=tempfile.TemporaryDirectory();self.addCleanup(td.cleanup);self.d=Path(td.name)
        self.gen=self.d/'gen.fa'
        self.gen.write_text('>s\n'+'A'*100+'nnnnn\nNNNNN'+'A'*100+'N'*9+'A'*30+'\n>next\nNNNN\n')
        self.gff=self.d/'genes.gff3';self.pep=self.d/'p.fa'
        self.gff.write_text('##gff-version 3\n'+''.join('s\tx\tCDS\t%d\t%d\t.\t+\t0\tID=c%d;protein_id=p%d\n'%(lo,hi,i,i) for i,(lo,hi) in enumerate([(5,7),(20,22),(35,37),(50,52),(65,67),(78,80),(85,87),(99,112),(115,118),(125,128),(135,138),(145,148),(155,158),(165,168),(175,178)])))
        self.pep.write_text(''.join('>p%d\nMELK\n'%i for i in range(15)))
    def test_bounds_at_wrapped_gap_and_no_crossing_on_unknown_hits(self):
        self.assertEqual(contig_flanks.genome_intervals(self.gen),{'s':[249,[[101,110]]],'next':[4,[]]})
        projected=contig_flanks.annotate(self.gff,self.gen,self.d)
        loc=read_gene_locations(projected)
        self.assertEqual(coding_flank_proteins(loc,['p6'],3),['p3','p4','p5'])
        ctx=candidate_context(loc,['p6','p7','p8','p11'],3)
        self.assertEqual(ctx['p6']['block_genes'],1)
        self.assertEqual(ctx['p6']['downstream_genes'],0)
        self.assertEqual(ctx['p11']['upstream_genes'],3)
        self.assertEqual(ctx['p11']['total_genes'],15)
        select_flanks(loc,{'p11':ctx['p11']},3,lambda c,p:'no_hit' if p==10 else 'hit',None)
        self.assertEqual(ctx['p11']['up_positions'],[11,9])
        self.assertIn('insufficient_upstream_hit_genes',ctx['p11']['reasons'])
        m=read_merged_gene_locations(str(projected)+','+str(self.gff))
        self.assertIn('p6',m['ambiguous_ids'])
    def test_same_thin_foreign_defer_and_resume(self):
        target=self.d/'targets';target.write_text('p0\np3\np11\n')
        db=self.d/'db';db.mkdir();(db/'READY').touch()
        argv=['--prefilter-flanks','-fl',str(self.pep),'-gnm',str(self.gen),'-gff3',str(self.gff),'-target',str(target),'-db',str(db),'-id','10','--workdir',str(self.d/'screen')]
        def swiss(q,*args,**kwargs):return {p:dict(reason='foreign' if p=='p14' else 'same',taxids=['20'],bits=90) for p in q}
        def thin(ps,*args):return {p:(100,['20']) for p in ps}
        with patch.object(pf.swiss,'rank_reader',return_value=lambda t:'Euk' if t=='10' else 'Bac'), patch.object(pf.swiss,'search',side_effect=swiss), patch.object(pf,'thin_search',side_effect=thin) as check:
            for i in (1,2,2):pf.main(argv+['--shards','2','--shard',str(i)])
            self.assertEqual(check.call_count,0)
        lines=[]
        for a in sorted((self.d/'screen').glob('part*/targets.audit.tsv.gz')):
            with gzip.open(a,'rt') as f:lines+=f.readlines()[1:]
        states={s.split('\t')[0]:s.split('\t')[5] for s in lines}
        self.assertEqual(states,dict(p0='insufficient_physical',p3='defer_adjacent_target',p11='defer_thin'))
    def test_annotated_circle_wraps_both_flanks_and_candidate_blocks(self):
        self.gen.write_text('>s\n'+'A'*200+'\n')
        self.gff.write_text('##gff-version 3\ns\tx\tregion\t1\t200\t.\t+\t.\tID=s;Is_circular=true\n'+
            ''.join('s\tx\tCDS\t%d\t%d\t.\t+\t0\tID=c%d;protein_id=p%d\n'%(lo,hi,i,i)
                    for i,(lo,hi) in enumerate([(201,205),(30,32),(55,60),(81,88),(111,115),(149,155),(185,198)])))
        loc=read_gene_locations(contig_flanks.annotate(self.gff,self.gen,self.d))
        self.assertEqual(set(coding_flank_proteins(loc,['p0'],3)),set('p%d'%i for i in range(1,7)))
        ctx=candidate_context(loc,['p6','p0'],2)
        for g in ctx:
            self.assertEqual(set(ctx[g]['block_members']),{'p6','p0'})
            self.assertFalse(ctx[g]['reasons'])
        select_flanks(loc,ctx,2,lambda c,p:'hit',None)
        for g in ctx:
            c=ctx[g]
            self.assertEqual([loc['genelocation']['s'][i] for i in c['up_positions']],['p5','p4'])
            self.assertEqual([loc['genelocation']['s'][i] for i in c['down_positions']],['p1','p2'])
        self.assertEqual(contig_flanks.partition({1:(5,6,'+'),2:(17,20,'+'),3:(98,105,'+'),4:(101,120,'+')},
                                      [100,[[15,24]],True]),([(3,1),(2,),(4,)],[2,4]))
