"""Routing boundaries for query-only orthology."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import query_bmg
import query_orthology as qo


class QueryOrthologyTests(unittest.TestCase):
    def test_two_target_reciprocal_hits_and_no_evidence(self):
        genes = ['n__0@@1','n__1@@2']
        a,b = genes
        self.assertEqual(query_bmg.infer(genes, [])['groups'], [[a],[b]])
        result = query_bmg.infer(genes, [(a,b,100,200),(b,a,100,200)])
        self.assertEqual(result['groups'], [[a,b]])
        self.assertEqual(result['status'], 'two_target_best_hit')
        self.assertTrue(result['tree'].endswith(')S;'))

    def test_target_scope_skips_completed_and_unmapped(self):
        a,b,c,d,e = ['a@@1','b@@2','c@@2','d@@1','e@@1']
        rows = {n:[n,'',n,'input','','','H','NA','NA','TARGET'] for n in (a,b,c,d,e)}
        rows[c][9] = 'FLANKING'
        fam = [('H',[a,b,c]),('__nohog__:'+d,[d]),('Z',[e])]
        with tempfile.TemporaryDirectory() as tmp:
            state = Path(tmp)
            (state/'families/2').mkdir(parents=True)
            (state/'families/2/outputs.json').write_text('{}')
            def execute(cmd, **kw):
                path = Path(cmd[-1])
                self.assertEqual(json.loads(path.read_text())['families'], {'0':[a,b]})
                (path.parent/'0.json').write_text(json.dumps(dict(groups=[[a,b]], tree='(a,b)S;', status='inferred')))
            with patch.object(qo.runtime_bootstrap,'load', return_value=({}, {'diamond':'diamond','BUSCO Python':'python'})), patch.object(qo.subprocess,'run',side_effect=execute):
                result = qo.case_plan(SimpleNamespace(th=2,pj=1),range(3),fam,rows,state,state,200)
            self.assertEqual(result[0]['groups'],[[a,b],[c]])
            self.assertEqual(result[1]['status'],'no_oma_hog')
            self.assertNotIn(2,result)
            self.assertFalse((state/'query-orthology').exists())

    def test_no_cross_species_comparison(self):
        a,b='a@@1','b@@1'
        rows={n:[n]*9 for n in (a,b)}
        with tempfile.TemporaryDirectory() as tmp:
            state=Path(tmp)
            out=qo.case_plan(None,[0],[('H',[a,b])],rows,state,state,200)
            self.assertEqual(out[0]['groups'],[[a],[b]])
            self.assertEqual(out[0]['status'],'single_species')


class StrictRepresentativeTests(unittest.TestCase):
    def test_two_targets_can_be_orthologs_and_search_independently(self):
        a, b = 'a@@1', 'b@@2'
        hits = [(a,b,100,120), (b,a,100,120)]
        result = query_bmg.infer([a,b], hits, {(a,b): 0.99})
        self.assertEqual(result['orthology_groups'], [[a,b]])
        self.assertEqual(result['groups'], [[a],[b]])
        result = query_bmg.infer([a,b], hits, {(a,b): 0.95, (b,a): 0.95})
        self.assertEqual(result['tree_queries'], {a: [a,b]})

    def test_three_joint_tips_and_closest_projection(self):
        a, b, c, d = members = [f'n@@{i}' for i in range(4)]
        scores = {(x,y): 0.98 for x in members for y in members if x != y}
        scores[a,d] = scores[d,a] = 0.95
        scores[b,d] = scores[d,b] = 0.99
        plan = query_bmg.representative_plan([members], scores, scores)
        self.assertEqual(plan['tree_queries'][a], [a,d,c])
        self.assertEqual(plan['tree_source'][b], d)

    def test_no_chain_merge_or_tied_copy(self):
        a,b,c = 'a@@1','b@@2','c@@3'
        ab_bc = {(a,b):1,(b,a):1,(b,c):1,(c,b):1}
        plan = query_bmg.representative_plan([[a,b,c]], ab_bc, ab_bc)
        self.assertEqual(plan['groups'], [[a,b],[c]])
        ab = {(a,b):1,(b,a):1}
        plan = query_bmg.representative_plan([[a,b]], [*ab,(a,'other@@2')], ab)
        self.assertEqual(plan['groups'], [[a],[b]])

    def test_joint_focal_views_keep_real_tips_and_lengths(self):
        import member_artifacts
        from Bio import Phylo
        from io import StringIO
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            tree = folder/'raw.treefile'
            raw = '((a:0.1,b:0.2)91:0.3,(c:0.4,ref:0.5)92:0.6,ext:0.7);'
            tree.write_text(raw)
            phy = folder/'raw.phy.txt'
            phy.write_text('5 4\na AAAA\nb ABAA\nc AACA\nref ACCC\next ADDD\n')
            names = {n:'label_'+n for n in ('a','b','c')}
            names['ref'] = 'label_b'
            member_artifacts.joint_views(tree, phy, names, list('abc'), [names[n] for n in 'abc'])
            self.assertEqual({s[2] for s in member_artifacts.leaf_spans(tree.read_text())},
                             {'label_a','label_b','label_c','label_b__ref_ref','ext'})
            original = Phylo.read(StringIO(raw),'newick')
            for n in 'abc':
                focal = Phylo.read(folder/('focal-'+n+'.nwk'),'newick')
                self.assertEqual({t.name for t in focal.get_terminals()}, {names[n],'label_b__ref_ref','ext'})
                self.assertAlmostEqual(focal.distance(names[n],'ext'), original.distance(n,'ext'))
                self.assertEqual((folder/('focal-'+n+'.phy.txt')).read_text().splitlines(),
                                 ['3 4', {'a':'a AAAA','b':'b ABAA','c':'c AACA'}[n],'ref ACCC','ext ADDD'])
