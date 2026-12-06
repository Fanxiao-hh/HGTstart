import runpy
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BT = runpy.run_path(str(ROOT / 'blocks/buildtree'))


class FullBucketHitsTests(unittest.TestCase):
    def test_engine_limits(self):
        limit = BT['bucket_hit_limit']
        for engine in ('diamond', 'blastp', 'mmseqs'):
            self.assertEqual(limit(engine, 104001, False), 10000)
            self.assertEqual(limit(engine, 104001, True), 0 if engine == 'diamond' else 104001)

    def test_diamond_single_and_batch_feed_every_subject_to_gate(self):
        from early_prefilter import evaluate
        diamond = BT['find_tool']('diamond')
        seq = 'MDSFKLAGVRWTQYDEHNIPKSLFIVMQNATYEWSDGKDLRTGLAVCS'
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            faa = d / 'sub_A.faa'
            (d / 'subdb_list.txt').write_text('A\t120\n')
            faa.write_text(''.join(f'>n_{i}@@{1000+i}\n{seq}\n' for i in range(120)))
            subprocess.run([diamond, 'makedb', '--in', str(faa), '-d', str(faa)+'.dmnd'],
                           check=True, capture_output=True)
            q = d / 'query.fa'
            q.write_text('>Q\n'+seq+'\n')
            taxonomy = ({'11':'10','13':'10','10':'2','2':'1','1':'1'},
                        {'11':'species','13':'species','10':'genus','2':'superkingdom'}, {})
            for i in range(120):
                tid = str(1000+i)
                taxonomy[0][tid] = '10' if i < 7 else '2'
                taxonomy[1][tid] = 'species'
            for full, expected in [(False, 50), (True, 120)]:
                folder = d / str(full)
                folder.mkdir()
                base = str(folder / 'Q')
                BT['search_multi_subdb'](str(q), tmp, base, 'diamond', 1, 1e-5, all_hits=full)
                BT['search_multi_subdb_batch'](str(q), tmp, str(folder), 'diamond', 1, 1e-5,
                                               all_hits=full, shared=True)
                merged = str(folder / 'ex.txt')
                BT['load_multi_subdb_batch'](str(folder), 'Q', tmp, base, 'diamond', merged,
                                              require_complete=True, all_hits=full)
                for evidence in [base+'_2refseq_hmm', merged]:
                    record = evaluate('Q', [evidence], '11', taxonomy, (-1,-1,-1), 'genus')
                    self.assertEqual(record['subjects'], expected)
                    if full:
                        metrics = record['levels'][0]['balanced']
                        self.assertEqual((metrics['IN_SPECIES'],metrics['OUT_SPECIES']), (7,113))
                        for n in (1,3,5,10):
                            self.assertEqual(metrics[f'M_{n}'], min(n,7))
                            self.assertEqual(metrics[f'DELTA_{n}'], 0)
                if not full:
                    with self.assertRaises(RuntimeError):
                        BT['load_multi_subdb_batch'](str(folder), 'Q', tmp, base, 'diamond',
                                                      merged, all_hits=True)
