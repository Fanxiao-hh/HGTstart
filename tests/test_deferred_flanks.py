from pathlib import Path
from types import SimpleNamespace
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
import deferred_flanks as df
import prefilter_flanks as pf

class DeferredFlanksTests(unittest.TestCase):
    def test_only_unresolved_side_searched_and_shared_on_retry(self):
        with tempfile.TemporaryDirectory() as temp:
            state=Path(temp)
            prepared=state/'prepared'
            prepared.mkdir()
            gff=state/'g.gff'
            fasta=state/'p.fa'
            fasta.write_text(''.join('>'+p+'\n'+'MLK'*20+'\n' for p in 'abc'))
            gff.write_text(''.join(f's\t.\tCDS\t{i*20}\t{i*20+10}\t.\t+\t0\tID={p};protein_id={p}\n' for i,p in enumerate('abc',1)))
            a=SimpleNamespace(gff3=str(gff),gtf=None,gff=None,flank_n=1,workdir=str(prepared),db='db',taxonresolution=3)
            rows=[[p+'@@10','',p,str(fasta),'','','','','','TARGET' if p=='b' else 'FLANKING'] for p in 'abc']
            calls={p+'@@10':dict(reason='same' if p=='a' else 'needs_thin',protein=p,host='10',proteome=str(fasta)) for p in 'ac'}
            self.assertTrue(df.prepare(a,rows,calls))
            with patch.object(df,'rank_reader',return_value={'10':'Euk','11':'Euk'}.get), patch.object(pf,'thin_search',return_value={'c':(91,['11'])}) as run:
                for _ in range(2):
                    self.assertEqual(df.check(state,['b@@10'],a,1),{'b@@10':'same'})
                self.assertEqual(run.call_count,1)
                self.assertEqual(run.call_args.args[0],['c'])
