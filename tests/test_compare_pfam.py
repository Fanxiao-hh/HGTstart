"""Pfam statistics must not count weak or non-Pfam profile matches."""
import importlib.machinery
import importlib.util
from pathlib import Path
import tempfile
import sys
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
loader = importlib.machinery.SourceFileLoader('compare_pfam_test', str(ROOT / 'blocks/compare'))
spec = importlib.util.spec_from_loader(loader.name, loader)
mod = importlib.util.module_from_spec(spec)
loader.exec_module(mod)


def hit(acc='PF00001.1', ev='1e-20', iev='1e-15', score='40', bias='0', query='p1'):
    return ' '.join(['model', acc, '100', query, '-', '200', ev, '50', '0', '1', '1',
                     '1e-16', iev, score, bias, '1', '100', '5', '105', '4', '106', '0.99', 'description']) + '\n'


class ComparePfamTests(unittest.TestCase):
    def parse(self, text, ga=''):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td); (p / 'table').write_text(text); (p / 'ga').write_text(ga)
            return mod.parse_pfam_domains(p / 'table', ['p1', 'nohit'], p / 'ga')

    def test_mixed_profile_and_weak_hits_removed(self):
        rows = hit() + hit(acc='NF000001.1') + hit(acc='-', score='100') + hit(ev='1') + hit(iev='0.1')
        self.assertEqual(self.parse(rows), {'p1': [1, {'PF00001.1'}], 'nohit': [0, set()]})

    def test_ga_and_bias_filters(self):
        rows = hit(score='24') + hit(score='40', bias='41') + hit(score='25')
        self.assertEqual(self.parse(rows, 'PF00001.1\t25\n')['p1'][0], 1)

    def test_repeated_domains_and_types(self):
        result = self.parse(hit() + hit() + hit(acc='PF00002.2'))['p1']
        self.assertEqual(result, [3, {'PF00001.1', 'PF00002.2'}])

    def test_malformed_row_rejected(self):
        with self.assertRaises(ValueError):
            self.parse('malformed row\n')

    def test_nonfinite_score_rejected(self):
        with self.assertRaises(ValueError):
            self.parse(hit(iev='nan'))

    def test_one_case_merge_preserves_domain_statistics(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td); hmm = p / 'Pfam.hmm'; hmm.touch()
            def run(query, output, cmd, databases, threads, kind):
                self.assertEqual(threads,1); self.assertEqual(cmd[cmd.index('--cpu')+1],'1')
                self.assertEqual(len(databases),5)
                Path(output).write_text(hit())
                return True
            with mock.patch.object(mod, '_find_hmmscan', return_value='hmmscan'), \
                    mock.patch('search_cases.run', side_effect=run) as call:
                got = mod.pfam_domains({'p1': 'MAAA'}, ['p1'], str(hmm), td, 1)
            self.assertEqual(call.call_count, 1)
            self.assertEqual(got['p1'][0], 1)

    def test_failed_scan_does_not_look_like_zero_domains(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / 'Pfam.hmm'; p.touch()
            with mock.patch.object(mod, '_find_hmmscan', return_value='hmmscan'), \
                    mock.patch('search_cases.run', side_effect=RuntimeError('bad input')):
                with self.assertRaises(RuntimeError):
                    mod.pfam_domains({'p1': 'MAAA'}, ['p1'], str(p), td, 1)


if __name__ == '__main__':
    unittest.main()
