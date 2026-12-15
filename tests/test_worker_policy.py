import fcntl
import json
import os
from pathlib import Path
import sys
import tempfile
import time
import unittest
from argparse import Namespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'tools')]
import worker_policy as wp
import family_flow as flow
import case_history


class WorkerTests(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.root = Path(d.name)
        self.args = Namespace(step='1', case_id=1, th=2, pj=2, sst='mmseqs')
        self.data = dict(tail_helpers=1, case_n=3, cases=[[0],[1],[2]], query_orthology={},
                         max_active_cases=3, case_schedule=dict(workers=[1,2,3],predictions=[dict(workers=1)]*3))
        self.state = self.root/'.hgtstart6'
        self.state.mkdir()
        flow.atomic(flow.receipt(self.root, 1, 2), 'RUNNING\n')
        self.p = wp.Progress(self.root, 2, self.data, self.args)
        self.p.update(True, phase='units', available=90, units=100)
        self.lock = self.state/'case2.lock'

    def test_corrupt_sidecars_do_not_block_other_workers(self):
        for key, value in [('workers', 0), ('available', '90'), ('updated', None)]:
            wp.save(self.p.path_offer, dict(self.p.row, **{key: value}))
            with wp.lease(self.root, self.data, 1, self.args) as cid:
                self.assertIsNone(cid)
        for key, value in [('started', None), ('updated', float('nan')),
                           ('projected', 'unknown'), ('families', -1)]:
            wp.save(self.p.path, dict(self.p.row, **{key: value}))
            self.assertEqual(wp.snapshot(self.root), [])

    def test_memory_limits_must_be_finite(self):
        for m, job in [(float('inf'), 1), (10, float('nan')), (float('inf'), float('inf'))]:
            with self.assertRaises(ValueError):
                wp.plans(8, 2, m, job)

    def test_plans(self):
        for n in range(1, 130):
            layouts = wp.plans(n, 8, 19, 4, 'iqtree')
            for r in layouts:
                self.assertTrue(1 <= r['th'] * r['pj'] <= n)
                self.assertLessEqual(r['pj'], 4)
            self.assertEqual(len(layouts),len({(r['th'],r['pj']) for r in layouts}))
        with patch.dict(os.environ, SLURM_CPUS_PER_TASK='2'):
            self.assertLessEqual(wp.budget(64), 2)
        with self.assertRaises(ValueError):
            wp.plans(4, None, 1, 2)

    def test_lend_and_cap(self):
        with flow.locked(self.lock):
            first = wp.assignments(self.root, self.data, self.args, False)
            self.assertEqual(next(first)[1:], (1,False))
            worker, cid, helper = next(first)
            self.assertEqual((cid,helper,worker.case_id,worker.unit_worker), (2,True,2,True))
            self.assertEqual(self.args.case_id,1)
            with wp.lease(self.root,self.data,3,self.args) as other:
                self.assertIsNone(other)
            first.close()
            with wp.lease(self.root,self.data,3,self.args) as other:
                self.assertEqual(other,2)
            self.assertTrue((self.root/'case_commands/assisted/2.json').exists())

    def test_no_lending_without_live_owner(self):
        self.lock.touch()
        with wp.lease(self.root,self.data,1,self.args) as cid:
            self.assertIsNone(cid)
        with flow.locked(self.lock):
            for change in [dict(tail_helpers=0),dict(cases=[[0],[1,3],[2]]),dict(max_active_cases=2)]:
                self.assertEqual(len(list(wp.assignments(self.root,dict(self.data,**change),self.args,False))),1)
            self.p.close()
            self.assertEqual(len(list(wp.assignments(self.root,self.data,self.args,False))),1)

    def test_status(self):
        self.p.update(True, projected=60)
        x, = wp.snapshot(self.root, time.time()+500)
        self.assertTrue(x['over_projection'] and x['activity_unverified'])
        flow.atomic(flow.receipt(self.root,1,2),'DONE\n')
        self.assertEqual(wp.snapshot(self.root),[])

    def test_nonblocking_then_revisit(self):
        with flow.locked(self.root/'.claim_0.lock'):
            queue = wp.claims(self.root,[0,1],False)
            self.assertEqual(next(queue),(1,True))
            self.assertEqual(list(wp.claims(self.root,[0,1],True)),[])
        self.assertEqual(list(queue),[(0,True)])

    def test_unit_failure_resume_and_scan_equality(self):
        src = self.root/'scan'
        src.write_bytes(b'# header\nx 1 A one\nx 2 B two\nx 3 A three\n')
        a = self.args
        a.lean_scratch = True
        names = ['A','B','C']
        record = dict(orthology_groups=[[n] for n in names],domain_queries={n:[n] for n in names})
        scratch = self.root/'scratch'
        scratch.mkdir()
        observed = []
        def build(*args, **kwargs):
            path, dest = args[5], args[10]
            self.assertEqual(len(list(scratch.glob('ortho-*.tbl'))),1)
            self.assertFalse((scratch/'typed_pool_cache').exists())
            (scratch/'typed_pool_cache').mkdir()
            if dest.name == '1' and len(observed)==1:
                observed.append('interrupted')
                raise RuntimeError('injected')
            observed.append(path.read_bytes())
            flow.atomic(dest/'outputs.json','{}')
        def run():
            flow.typed_family(a,self.state,0,('H',names),{},src,scratch,self.root/'stage',record,
                              [(n,[n]) for n in names])
        with patch.object(flow,'family',side_effect=build):
            with self.assertRaisesRegex(RuntimeError,'injected'):
                run()
            run()
            run()
        self.assertEqual(observed,[b'x 1 A one\nx 3 A three\n','interrupted',b'x 2 B two\n',b''])
        self.assertTrue((self.state/'families/0/outputs.json').is_file())
        self.assertFalse(any(scratch.iterdir()))

    def test_history(self):
        data=dict(self.data,config=dict(mode='singlegenome', parameters={}))
        for cid in (1,2,3):
            flow.atomic(flow.receipt(self.root,1,cid),'DONE\n')
        wp.save(self.root/'case_commands/assisted/2.json',{})
        wp.save(self.root/'case_commands/lent/1.json',{})
        data['families']=[('h',['a'])]*3
        wp.save(self.root/'case_commands/manifest.json',data)
        flow.atomic(self.state/'prepared/filesdir/all.faa','>a\nAA\n')
        rows=list(case_history.records(self.root,'run',{i:(5,4) for i in (1,2,3)}))
        self.assertEqual([r['case'] for r in rows],[3])

    def test_selector(self):
        self.assertEqual(flow.selectors(['--tail-helpers','2','--lean-scratch']),['--lean-scratch'])
        a=Namespace(tail_helpers=2,lean_scratch=True)
        self.assertEqual(flow.config(a,'x')['parameters'],{})

    def test_pipeline_lends_after_done_only(self):
        from contextlib import ExitStack
        a = self.args
        a.workdir=str(self.root)
        a.case=0
        a.clust='hog+revolutionhtl'
        a.node_scratch=False
        a.max_active_cases=None
        a.prefilter='off'
        data=dict(self.data, config=flow.config(a,'singlegenome'), node_scratch=False,
                  families=[['h0',['a']],['h1',['b']],['h2',['c']]],
                  query_orthology=dict(query_residues=1234))
        flow.atomic(flow.receipt(self.root,0),'DONE\n')
        wp.save(self.root/'case_commands/manifest.json',data)
        seen=[]
        def build(args, state, gid, *rest, **kw):
            seen.append((gid,getattr(args,'unit_worker',False)))
            if gid==0:
                flow.atomic(state/'families/0/outputs.json','{}')
            else:
                self.assertTrue(flow.done(flow.receipt(self.root,1,1)))
        with ExitStack() as ctx:
            ctx.enter_context(flow.locked(self.lock))
            for target, value in [('presets.resolve_run_cohort_lca',None),
                                  ('query_orthology.case_plan',{}),
                                  ('family_flow.cs.read_qid',[]),
                                  ('family_flow.scan_case',None),('family_flow.ex_case',None),
                                  ('family_flow.vog_case',None),('case_balance.sample',None)]:
                ctx.enter_context(patch(target,return_value=value))
            ctx.enter_context(patch.object(flow,'family',side_effect=build))
            flow.run(a,'singlegenome',None)
        self.assertEqual(seen,[(0,False),(1,True)])
        self.assertTrue(wp.running(self.root,2))
        self.assertFalse(flow.done(flow.receipt(self.root,1,3)))

    def test_spent_allocation_and_stale_offer(self):
        with flow.locked(self.lock):
            with patch.dict(os.environ,SLURM_JOB_END_TIME=str(int(time.time()+5))):
                self.assertEqual(len(list(wp.assignments(self.root,self.data,self.args,False))),1)
            self.p.row['updated']=time.time()-600
            wp.save(self.p.path_offer,self.p.row)
            self.assertEqual(len(list(wp.assignments(self.root,self.data,self.args,False))),1)
