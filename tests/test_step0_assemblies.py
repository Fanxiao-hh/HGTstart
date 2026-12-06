import sys
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import family_flow as flow
import step0_assemblies as shard


class AssemblyStep0Tests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.state = self.root / '.hgtstart6'
        self.folder = self.state / 'assemblies'
        self.manifest = self.root / 'case_commands/manifest.json'
        self.protein = self.root / 'input.faa'
        self.protein.write_text('>p1\nMAVAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n>p2\nMTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n')
        self.args = Namespace(workdir=str(self.root), fls=[str(self.protein)], ids=['42'],
                              db=str(self.root), case=10000, max_active_cases=None,
                              node_scratch=False, omamer_db=str(self.protein), clust='hog',
                              th=1, pj=1, step='0', step0_part='1', savestoragespace=True)

    def plan(self):
        return shard.plan_for(self.args, 'multigenomes', self.state, self.manifest)

    def test_retry_core_after_oma_and_empty_busco_is_valid(self):
        plan = self.plan()
        def annotate(cmd):
            table = Path(cmd[cmd.index('-o') + 1])
            table.write_text('qseqid\thogid\nn__0@@42\tHOG:1\nn__1@@42\tna\n')
        with patch.object(shard.cs, 'run', side_effect=annotate) as run:
            with patch.object(shard.cs, 'step0_coregene', side_effect=RuntimeError('interrupted')):
                with self.assertRaises(RuntimeError):
                    shard.assembly(self.args, self.folder, plan, 0)
            self.assertFalse((self.folder / '1/done').exists())
            def core(a, lineages):
                result = Path(a.workdir) / 'coregene/core_ids.txt'
                result.parent.mkdir()
                result.touch()
            with patch.object(shard.cs, 'step0_coregene', side_effect=core) as busco:
                shard.assembly(self.args, self.folder, plan, 0)
                shard.assembly(self.args, self.folder, plan, 0)
            self.assertEqual(busco.call_count, 1)
            self.assertEqual(run.call_count, 1)
        self.assertTrue(flow.done(self.folder / '1/done'))
        self.assertFalse(flow.done(flow.receipt(self.root, 0)))

    def test_plan_rejects_mutated_inputs_and_serial_mixing(self):
        self.plan()
        self.protein.write_text('>replacement\nMGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n')
        with self.assertRaisesRegex(ValueError, 'differ'):
            self.plan()
        (self.folder / 'plan.json').unlink()
        (self.state / 'prepared').mkdir()
        with self.assertRaisesRegex(ValueError, 'serial'):
            self.plan()

    def test_incomplete_merge_and_step1_selectors(self):
        with self.assertRaisesRegex(ValueError, 'Missing assemblies: 1'):
            shard.merge(self.args, 'multigenomes', self.state, self.manifest, self.plan())
        self.assertFalse(self.manifest.exists())
        self.assertEqual(flow.selectors(['--step0-part=merge', '--step', '0', '-th', '1']),
                         ['-th', '1'])
        self.assertNotIn('step0_part', flow.config(self.args, 'multigenomes')['parameters'])

    def test_target_order_flanking_and_assembly_without_query(self):
        self.protein.write_text('>p1\nMAVAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n>p2\nMTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n>other\nMVAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n')
        b = self.root / 'b.faa'
        c = self.root / 'c.faa'
        b.write_text('>b1\nMAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n')
        c.write_text('>unused\nMELAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n')
        self.args.fls += [str(b), str(c)]
        self.args.ids += ['42', '7']
        self.args.target = 'b1,p1'
        with patch.object(shard.cs, 'collect_flanking_gene_ids', return_value=['p2']):
            plan = shard.plan_for(self.args, 'multiseqs', self.state, self.manifest)
        self.assertEqual([a['count'] for a in plan['assemblies']], [2, 1, 0])
        self.assertEqual((self.folder / 'all.faa').read_text(),
                         '>n__0@@42\nMAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n>n__1@@42\nMAVAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n>n__2@@42\nMTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n')
        self.assertEqual((self.folder / '1/output/queries.faa').read_text(),
                         '>n__1@@42\nMAVAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n>n__2@@42\nMTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n')
        def core(a, lineages):
            self.assertEqual(a.fls, [str(c)])
            result = Path(a.workdir) / 'coregene/core_ids.txt'
            result.parent.mkdir()
            result.touch()
        with patch.object(shard.cs, 'run') as omamer, patch.object(shard.cs, 'step0_coregene', side_effect=core):
            shard.assembly(self.args, self.folder, plan, 2)
        omamer.assert_not_called()
        self.assertTrue(flow.done(self.folder / '3/done'))

    def test_missing_duplicate_and_wrong_hog_rows(self):
        path = self.root / 'hog.tsv'
        for values in [('a',), ('a','a'), ('a','c')]:
            path.write_text('qseqid\thogid\n' + ''.join(k + '\tna\n' for k in values))
            with self.assertRaises(ValueError):
                shard.validate_hogs(path, {'a', 'b'})
