"""Defaults must survive the real caller -> block -> native command route."""
import argparse
import importlib.machinery
import importlib.util
import inspect
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'lib'))
import caller_steps


def load(relative):
    loader = importlib.machinery.SourceFileLoader('defaults_' + Path(relative).name,
                                                 str(ROOT / relative))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


class Parsed(Exception):
    def __init__(self, args):
        self.args_value = args


def parser_arguments(module, argv):
    real = argparse.ArgumentParser.parse_args
    def intercept(parser, *args, **kwargs):
        raise Parsed(real(parser, argv))
    with patch.object(argparse.ArgumentParser, 'parse_args', intercept):
        try:
            module.main()
        except Parsed as stop:
            return stop.args_value
    raise AssertionError('main did not parse arguments')


class ParameterDefaultsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.callers = {name: load('callers/' + name) for name in
                       ('singleseq', 'singlegenome', 'multiseqs', 'multigenomes')}
        cls.buildtree = load('blocks/buildtree')
        cls.infer = load('blocks/inferHGT')

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.native = self.base / 'vendor/native'
        self.native.parent.mkdir()
        self.native.write_text('#!/bin/sh\nexit 0\n')
        self.native.chmod(0o755)
        vendor_root = patch.object(self.infer, 'BASE_DIR', str(self.base))
        vendor_root.start(); self.addCleanup(vendor_root.stop)

    def caller(self, name='multiseqs', extra=()):
        return self.callers[name].parse_args(['-fl', 'proteins.fa', '-db', self.tmp.name,
                                               '-id', '9606', *extra])

    def test_all_caller_defaults_and_explicit_overrides(self):
        expected = {'tt': None, 'py': 100, 'cs': 50, 'sf': 10,
                    'ssnode': 2, 'asnode': 2, 'outgroupsize': 3,
                    'minimalReceptorNumber': 2, 'minimalDonorNumber': 2}
        for name in self.callers:
            with self.subTest(mode=name):
                args = self.caller(name)
                for key, value in expected.items():
                    self.assertEqual(getattr(args, key), value, key)
                custom = self.caller(name, ['-tt', '99', '-py', '11', '-cs', '12', '-sf', '13',
                                            '-ssn', '0', '-asn', '0', '-ogs', '0', '-mrn', '0', '-mdn', '0'])
                self.assertEqual((custom.tt, custom.py, custom.cs, custom.sf), (99, 11, 12, 13))
                self.assertEqual((custom.ssnode, custom.asnode, custom.outgroupsize,
                                  custom.minimalReceptorNumber, custom.minimalDonorNumber), (0, 0, 0, 0, 0))

    def test_buildtree_direct_cli_defaults(self):
        args = parser_arguments(self.buildtree, ['-q', 'q.fa', '-db', 'db.fa', '-o', 'out'])
        self.assertEqual((args.total, args.phylum, args.class_n, args.self_n), (None, 100, 50, 10))

    def test_infer_direct_cli_and_function_defaults(self):
        args = parser_arguments(self.infer, ['-dbpath', self.tmp.name])
        for key, value in {'ssnode': 2, 'asnode': 2, 'outgroupsize': 3,
                           'minimalReceptorNumber': 2, 'minimalDonorNumber': 2}.items():
            self.assertEqual(getattr(args, key), value)
        signature = inspect.signature(self.infer.run_nestedIn13_for_all_donors)
        for key, value in {'ssnode': 2, 'asnode': 2, 'outgroupsize': 3, 'mrn': 2, 'mdn': 2}.items():
            self.assertEqual(signature.parameters[key].default, value)

    def test_auto_budget_uses_real_bucket_count_and_explicit_override(self):
        bucket = self.base / 'subdb_list.txt'
        self.assertEqual(self.buildtree.sampling_budget(), 250)
        bucket.write_text(''.join(f'p{i}\t10\n' for i in range(150)) + '\n#comment\np0\t10\n')
        self.assertEqual(self.buildtree.sampling_budget(None, self.tmp.name), 300)
        self.assertEqual(self.buildtree.sampling_budget(75, self.tmp.name), 75)
        bucket.write_text('p1\t10\n')
        self.assertEqual(self.buildtree.sampling_budget(None, self.tmp.name), 250)

    def test_auto_budget_unions_main_and_ex_buckets(self):
        main = self.base / 'main'
        excluded = self.base / 'excluded'
        main.mkdir(); excluded.mkdir()
        (main / 'subdb_list.txt').write_text(''.join(f'p{i}\t10\n' for i in range(100)))
        (excluded / 'subdb_list.txt').write_text(''.join(f'p{i}\t10\n' for i in range(50, 160)))
        self.assertEqual(self.buildtree.sampling_budget(None, str(main), (str(excluded),)), 320)
        self.assertEqual(self.buildtree.sampling_budget(42, str(main), (str(excluded),)), 42)

    def test_caller_does_not_send_a_fake_auto_cap(self):
        args = self.caller()
        cmd = caller_steps._buildtree_cmd(args, 'query.fa', 'db.fa', 'subdb', True, 'out')
        self.assertNotIn('-tt', cmd)
        self.assertNotIn('None', cmd)
        for flag, value in [('-py', '100'), ('-cs', '50'), ('-sf', '10')]:
            self.assertEqual(cmd[cmd.index(flag) + 1], value)
        args.tt = 90
        cmd = caller_steps._buildtree_cmd(args, 'query.fa', 'db.fa', 'subdb', True, 'out')
        self.assertEqual(cmd[cmd.index('-tt') + 1], '90')

    def test_round1_receives_cli_sampling_caps_for_every_mode(self):
        import round1_pool
        taxdump = self.base / 'routinedatabase/taxdump'
        taxdump.mkdir(parents=True)
        for mode in self.callers:
            for flags in ([], ['-tt', '80', '-py', '20', '-cs', '10', '-sf', '4'],
                          ['-tt', '0', '-py', '0', '-cs', '0', '-sf', '0']):
                args = self.caller(mode, flags)
                with self.subTest(mode=mode, flags=flags), patch.object(round1_pool.subprocess, 'run', return_value=SimpleNamespace(returncode=0)) as launch:
                    round1_pool.run_round1_query('python', 'buildtree', args, 'q', 'db',
                                                 '', '', '', str(self.base), str(self.base / 'q'))
                    first = launch.call_args.args[0]
                    second = caller_steps._buildtree_cmd(args, 'q', 'db', '', False, str(self.base))
                    for command in (first, second):
                        for name in ('tt', 'py', 'cs', 'sf'):
                            flag = '-' + name
                            if getattr(args, name) is None:
                                self.assertNotIn(flag, command)
                            else:
                                self.assertEqual(command[command.index(flag) + 1], str(getattr(args, name)))
                    if flags:
                        self.assertEqual(first[first.index('-taxdump') + 1], str(taxdump))

    def test_caller_preserves_zero_thresholds_to_infer(self):
        args = self.caller(extra=['-ssn', '0', '-asn', '0', '-ogs', '0', '-mrn', '0', '-mdn', '0'])
        args.workdir = self.tmp.name
        args.target_resolved = ''
        args.singleseq_mode = False
        with patch.object(caller_steps, 'run') as run, patch.object(caller_steps, 'dedup_hgt_events'):
            caller_steps.step3_inferhgt(args)
        cmd = run.call_args_list[0].args[0]
        for flag in ['-ssn', '-asn', '-ogs', '-mrn', '-mdn']:
            self.assertEqual(cmd[cmd.index(flag) + 1], '0', flag)

    def test_infer_preserves_zero_thresholds_to_native(self):
        trees = self.base / 'treedir'
        trees.mkdir()
        process = MagicMock()
        process.wait.return_value = 0
        with patch.object(self.infer, '_available_mem_gb', return_value=100), \
             patch.object(self.infer, '_nested_dbpath', return_value=self.tmp.name), \
             patch.object(self.infer.subprocess, 'Popen', return_value=process) as popen, \
             patch.object(self.infer, '_log'):
            self.infer.run_nestedIn13_for_all_donors(
                str(trees), self.tmp.name, 'Host', donor='Donor',
                ssnode=0, asnode=0, outgroupsize=0, mrn=0, mdn=0,
                binpath=str(self.native))
        cmd = popen.call_args.args[0]
        for flag in ['-ssn', '-asn', '-ogs', '-mrn', '-mdn']:
            self.assertEqual(cmd[cmd.index(flag) + 1], '0', flag)

    def test_native_launch_preserves_spaces_and_literal_shell_characters(self):
        work = self.base / 'run with spaces'
        trees = work / 'tree files'
        trees.mkdir(parents=True)
        database = self.base / 'database with spaces'
        database.mkdir()
        binary = self.base / 'vendor/native tool'
        binary.write_text(
            '#!/usr/bin/env python3\n'
            'import json, pathlib, sys\n'
            "trees = pathlib.Path(sys.argv[sys.argv.index('-dir') + 1])\n"
            "(trees.parent / 'argv.json').write_text(json.dumps(sys.argv[1:]))\n")
        binary.chmod(0o755)
        outgroup = self.base / 'outgroup names.txt'
        outgroup.write_text('Outgroup\n')
        donor = 'Donor group; literal'
        optional = 'Host group $(literal)'
        with patch.object(self.infer, '_available_mem_gb', return_value=100), \
             patch.object(self.infer, '_nested_dbpath', return_value=str(database)), \
             patch.object(self.infer, '_log'):
            self.infer.run_nestedIn13_for_all_donors(
                str(trees), str(database), 'Host', donor=donor, optional=optional,
                ignore='ignored group', root_method='outgroup',
                root_outgroup=str(outgroup), binpath=str(binary))
        cmd = json.loads((work / 'argv.json').read_text())
        for flag, value in [('-dir', str(trees)), ('-dbpath', str(database)),
                            ('-don', donor), ('-opt', optional),
                            ('-ign', 'ignored group'), ('--root-outgroup', str(outgroup))]:
            self.assertEqual(cmd[cmd.index(flag) + 1], value, flag)

    def test_unknown_or_low_memory_runs_serially_without_idle_wait(self):
        trees = self.base / 'treedir'
        trees.mkdir()
        for available in (1, float('inf')):
            events = []

            def launch(cmd, **kwargs):
                donor = cmd[cmd.index('-don') + 1]
                events.append(('start', donor))
                self.assertEqual(cmd[cmd.index('-thd') + 1], '8')
                process = MagicMock()
                process.wait.side_effect = lambda: events.append(('wait', donor)) or 0
                return process

            with self.subTest(available=available), \
                 patch.object(self.infer, '_available_mem_gb', return_value=available), \
                 patch.object(self.infer, '_nested_dbpath', return_value=self.tmp.name), \
                 patch.object(self.infer.subprocess, 'Popen', side_effect=launch), \
                 patch.object(self.infer.time, 'sleep', side_effect=AssertionError('idle wait')), \
                 patch.object(self.infer, '_log'):
                self.infer.run_nestedIn13_for_all_donors(
                    str(trees), self.tmp.name, 'Host', donor='A,B,C',
                    thread=8, binpath=str(self.native))
            self.assertEqual(events, [(event, donor) for donor in 'ABC'
                                      for event in ('start', 'wait')])

    def test_native_override_outside_vendor_is_rejected(self):
        trees = self.base / 'treedir'
        trees.mkdir()
        with patch.object(self.infer, '_nested_dbpath', return_value=self.tmp.name), \
             patch.object(self.infer.subprocess, 'Popen') as popen, \
             self.assertRaisesRegex(FileNotFoundError, 'must belong'):
            self.infer.run_nestedIn13_for_all_donors(str(trees), self.tmp.name,
                'Host', donor='A', binpath=sys.executable)
        popen.assert_not_called()

    def test_all_launch_failures_are_reported_as_failure(self):
        trees = self.base / 'treedir'
        trees.mkdir()
        with patch.object(self.infer, '_available_mem_gb', return_value=100), \
             patch.object(self.infer, '_nested_dbpath', return_value=self.tmp.name), \
             patch.object(self.infer.subprocess, 'Popen', side_effect=OSError('cannot launch')), \
             patch.object(self.infer, '_log'), \
             self.assertRaisesRegex(RuntimeError, 'failed for all 2 donor'):
            self.infer.run_nestedIn13_for_all_donors(
                str(trees), self.tmp.name, 'Host', donor='A,B', binpath=str(self.native))


if __name__ == '__main__':
    unittest.main()
