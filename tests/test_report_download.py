import importlib.machinery
import importlib.util
from pathlib import Path
import tempfile
import unittest
from urllib.parse import unquote

loader = importlib.machinery.SourceFileLoader('report_download_test', str(Path(__file__).resolve().parents[1] / 'blocks/visualization'))
spec = importlib.util.spec_from_loader(loader.name, loader)
mod = importlib.util.module_from_spec(spec); loader.exec_module(mod)


class ReportDownloadTests(unittest.TestCase):
    def test_download_is_present_and_quotes_special_names(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td); tree = root / 'gene #1&2@@99.treefile'; tree.write_text('(a:1,b:1);\n')
            report = root / 'report'; report.mkdir()
            href = mod.copy_tree_download(str(tree), str(report))
            self.assertNotIn('#', href)
            self.assertEqual((report / unquote(href)).read_bytes(), tree.read_bytes())
            self.assertFalse((report / unquote(href)).is_symlink())

    def test_existing_file_in_report_is_safe(self):
        with tempfile.TemporaryDirectory() as td:
            tree = Path(td) / 'tree.nwk'; tree.write_text('(a,b);')
            self.assertEqual(mod.copy_tree_download(str(tree), td), 'tree.nwk')
            self.assertEqual(tree.read_text(), '(a,b);')


if __name__ == '__main__':
    unittest.main()
