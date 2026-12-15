import json
from pathlib import Path
import random
import sys
import tempfile
import unittest
from argparse import Namespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'tools')]
import case_balance as cb
import case_history as ch
import family_flow as flow


class BalanceTests(unittest.TestCase):
    def test_random_coverage(self):
        r = random.Random(544)
        for n in (1, 2, 3, 8, 70, 204):
            for budget in (1, 2, 3, 8, 32, 200):
                for coop in (True, False):
                    sizes = [r.choice([1, 1, 3, 70, 400, 5099]) for _ in range(n)]
                    costs = [s*r.uniform(0.3, 2.5) for s in sizes]
                    cases, teams = cb.allocate(costs, sizes, budget, coop)
                    self.assertEqual((cases, teams), cb.allocate(costs, sizes, budget, coop))
                    self.assertEqual(sorted(i for c in cases for i in c), list(range(n)))
                    self.assertTrue(all(cases))
                    self.assertLessEqual(sum(teams), budget)
                    for c, t in zip(cases, teams):
                        if t > 1:
                            self.assertTrue(coop)
                            self.assertEqual(len(c), 1)

    def test_prepare_resume_and_helper_dispatch(self):
        groups = [('large', ['n%d' % i for i in range(256)])]
        groups.extend((str(i), ['x%d' % i]) for i in range(30))
        rows = [(nid,) for _, members in groups for nid in members]
        with tempfile.TemporaryDirectory() as wd:
            state = Path(wd)
            prep = state/'prepared'
            (prep/'filesdir').mkdir(parents=True)
            (prep/'filesdir/all.faa').write_text(''.join('>'+r[0]+'\nMKT\n' for r in rows))
            manifest = state/'case_commands/manifest.json'
            args = Namespace(case=16, workdir=wd, clust='hog+revolutionhtl', tbt='FastTree',
                             qid_file='mock', balance_workers=True, case_cpus=16,
                             max_active_cases=8, node_scratch=False)
            key = cb.profile('singlegenome', vars(args))
            history = state/'train.jsonl'
            history.write_text(json.dumps(dict(schema=1, profile=key, features=[1,2,1,1,2],
                                                seconds=100, cpus=16, run='old')))
            args.case_history = str(history)
            with patch.object(flow.cs,'read_qid',return_value=rows), \
                 patch.object(flow.cs,'group_by_clust',return_value=(groups,None)), \
                 patch('query_orthology.database_info',return_value={'query_residues':858}):
                m = flow.finish_prepare(args,'singlegenome',state,manifest,prep,args)
            self.assertEqual(m['case_schedule']['history_cases'],1)
            self.assertEqual(m['case_schedule']['missing_lengths'],0)
            self.assertEqual(flow.worker_count(m),16)
            self.assertEqual(flow.resolve_worker(m,16),(1,True))
            self.assertEqual(m['max_active_cases'],8)
            history.unlink()
            before = manifest.read_bytes()
            r = flow.prepare(args,'singlegenome',None,state,manifest)
            flow.check_config(args,'singlegenome',r)
            self.assertEqual(before,manifest.read_bytes())
            self.assertEqual(r['case_schedule'],m['case_schedule'])

    def test_lengths(self):
        with tempfile.TemporaryDirectory() as wd:
            fd = Path(wd)/'filesdir'
            fd.mkdir()
            (fd/'all.faa').write_text('>a desc\nTAG\nM\n>b\n'+'A'*400+'\n')
            x, missing = cb.measure([('g', ['a']), ('h', ['b']), ('i',['c'])], wd)
            self.assertEqual(missing, 1)
            self.assertEqual(x[0][2], 0.01)
            self.assertLess(cb.dot(x[0], cb.PRIOR), cb.dot(x[1], cb.PRIOR))

    def test_budget_and_legacy(self):
        groups = [('big', range(5099))] + [(str(i), [i]) for i in range(600)]
        features = [[1, len(ids), len(ids), len(ids), len(ids)] for _,ids in groups]
        cases, model = cb.plan(groups, 20, features, 0, [], [], 16, True)
        self.assertLess(len(cases), 20)
        self.assertEqual(len(model['workers']), 20)
        self.assertIsNone(model['predictions'][0]['projected_seconds'])
        m = dict(case_n=len(cases), case_schedule=model, query_orthology={}, cases=cases)
        self.assertEqual(flow.resolve_worker(m, 20), (1, True))
        self.assertEqual(flow.resolve_worker(m, 1), (1, False))
        self.assertEqual(flow.resolve_worker({'case_n': 200}, 200), (200, False))
        self.assertIsNone(cb.sample(m, 1, 2, 16))
        self.assertEqual(cb.sample(m, 2, 2, 16)['cpus'], 16)
        with self.assertRaises(ValueError):
            flow.resolve_worker(m, 21)
        with tempfile.TemporaryDirectory() as wd:
            manifest = Path(wd)/'manifest.json'
            flow.write_commands(Namespace(workdir=wd), m, manifest, 'singlegenome')
            self.assertEqual(sum(s.startswith('cd ') for s in (Path(wd)/'step1.commands.sh').read_text().splitlines()), 20)
            self.assertTrue((Path(wd)/'step1.predictions.tsv').exists())
            self.assertEqual(json.loads(manifest.read_text())['case_schedule'],model)

    def test_calibration(self):
        x = [1, 2, 1, 1, 2]
        obs = dict(schema=1, case=1, profile=['sg'], run='train', features=x, seconds=50, cpus=8)
        def estimate(key, cpu):
            _, plan = cb.plan([('a',['a','b'])], 1, [x], 0, [key], [obs], cpu, False)
            return plan['predictions'][0]['projected_seconds']
        self.assertEqual(estimate('sg', 8), 50)
        self.assertEqual(estimate('sg', 16), 25)
        self.assertIsNone(estimate('ms', 8))
        with self.assertRaises(ValueError):
            cb.fit([dict(obs, seconds=-5)], 8)

    def test_accounting(self):
        with tempfile.TemporaryDirectory() as wd:
            path = Path(wd)/'data'
            path.write_text('1_1|COMPLETED|0:0|13|16\n1_2|FAILED|1:0|20|16\n'
                            '1_3|COMPLETED|1:0|30|16\n1_4|RUNNING|0:0|5|8\n2_1|COMPLETED|0:0|24|8\n')
            self.assertEqual(ch.accounting_rows(path,'1'),{1:(13,16)})

    def test_history_flags_not_part_of_scientific_config(self):
        args = Namespace(case_history='/data/train', balance_workers=True, case_cpus=16, tbt='FastTree')
        self.assertEqual(flow.config(args, 'singlegenome')['parameters'], {'tbt':'FastTree'})
        self.assertEqual(flow.selectors(['--case-history', '/data/train', '--case-cpus=16',
                                         '--balance-workers', '-tbt', 'FastTree']), ['-tbt', 'FastTree'])

    def test_equal_family_sizes_variable_lengths(self):
        groups = [(str(i), [i]) for i in range(6)]
        features = [[1,1,n,n*n,1] for n in (9,1,9,1,1,1)]
        cases, _ = cb.plan(groups, 2, features, 0, [], [], 8, False)
        self.assertFalse(any(0 in c and 2 in c for c in cases))

if __name__ == '__main__':
    unittest.main()
