"""CodonW platform dispatch and error propagation."""
import contextlib
import importlib.machinery
import importlib.util
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
loader = importlib.machinery.SourceFileLoader('codonw_runtime_test', str(ROOT / 'blocks/codonUsage'))
spec = importlib.util.spec_from_loader(loader.name, loader)
mod = importlib.util.module_from_spec(spec)
loader.exec_module(mod)


class CodonwRuntimeTests(unittest.TestCase):
    def test_linux_uses_native_binary(self):
        cmd = mod.codonw_command('input', 'result', 'blk', platform='linux')
        self.assertEqual(cmd[0], mod.CODONW_BIN)
        self.assertNotIn('arch', cmd)

    def test_mac_preserves_rosetta_dispatch(self):
        cmd = mod.codonw_command('input', 'result', 'blk', platform='darwin')
        self.assertEqual(cmd[:3], ['arch', '-x86_64', mod.CODONW_BIN])

    def test_success_keeps_diagnostics(self):
        with tempfile.TemporaryDirectory() as td:
            result = Path(td) / 'test_results.txt'; result.write_text('title\tGC\np_1\t0.5\n')
            proc = mock.Mock(returncode=0)
            with mock.patch.object(mod.subprocess, 'Popen', return_value=proc) as launch:
                got = mod.run_codonw('input', td, 'test')
            self.assertEqual(got[0], str(result))
            self.assertTrue((Path(td) / 'test_codonw.stderr.log').exists())
            self.assertEqual(launch.call_args.kwargs['cwd'], td)
            self.assertIn('test_results.txt', launch.call_args.args[0])

    def test_nonzero_rejects_partial_output(self):
        with tempfile.TemporaryDirectory() as td:
            (Path(td) / 'test_results.txt').write_text('partial\n')
            proc = mock.Mock(returncode=7)
            with mock.patch.object(mod.subprocess, 'Popen', return_value=proc):
                with self.assertRaises(RuntimeError):
                    mod.run_codonw('input', td, 'test')

    def test_empty_output_is_error(self):
        with tempfile.TemporaryDirectory() as td:
            proc = mock.Mock(returncode=0)
            with mock.patch.object(mod.subprocess, 'Popen', return_value=proc):
                with self.assertRaises(RuntimeError):
                    mod.run_codonw('input', td, 'test')

    def test_timeout_reaps_child(self):
        with tempfile.TemporaryDirectory() as td:
            proc = mock.Mock(returncode=-9)
            proc.communicate.side_effect = [subprocess.TimeoutExpired('codonw', 600), (None, None)]
            with mock.patch.object(mod.subprocess, 'Popen', return_value=proc):
                with self.assertRaises(RuntimeError):
                    mod.run_codonw('input', td, 'test')
            proc.kill.assert_called_once()
            self.assertEqual(proc.communicate.call_count, 2)

    def test_empty_analysis_must_not_exit_successfully(self):
        argv = ['codonUsage', '-gnm', __file__, '-gff3', __file__, '-hgt-ids', __file__,
                '-core-ids', __file__, '-outdir', '.']
        with mock.patch.object(sys, 'argv', argv), mock.patch.object(mod, 'run_codon_compare', return_value={}):
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as caught:
                mod.main()
        self.assertNotEqual(caught.exception.code, 0)


if __name__ == '__main__':
    unittest.main()
