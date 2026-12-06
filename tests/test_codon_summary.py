import importlib.machinery
import importlib.util
from pathlib import Path
import unittest

loader = importlib.machinery.SourceFileLoader('codon_summary_test', str(Path(__file__).resolve().parents[1] / 'blocks/codonUsage'))
spec = importlib.util.spec_from_loader(loader.name, loader)
mod = importlib.util.module_from_spec(spec); loader.exec_module(mod)


class CodonSummaryTests(unittest.TestCase):
    def test_even_median_averages_middle_pair(self):
        self.assertEqual(mod.summarize_index([1, 3, 5, 7], [1, 2, 3])[1], '4.0000')

    def test_insufficient_test_is_na(self):
        self.assertEqual(mod.summarize_index([1], [1, 2, 3, 4])[3], 'NA')

    def test_reference_not_tested_against_itself(self):
        self.assertEqual(mod.summarize_index([1, 2, 3, 4], [1, 2, 3, 4], False)[3], 'NA')

    def test_computed_test_is_valid(self):
        p = float(mod.summarize_index([1, 2, 3], [4, 5, 6])[3])
        self.assertTrue(0 <= p <= 1)


if __name__ == '__main__':
    unittest.main()
