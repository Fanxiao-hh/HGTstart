"""Regression tests for the public command-line entry points."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
import fixformat


class ReleaseChecks(unittest.TestCase):
    def test_missing_transcript_id_identifies_parent_without_writing_output(self):
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            pep = folder / 'input.faa'
            pep.write_text('>p1\nMK\n')
            gff = folder / 'input.gff'
            gff.write_text('ref\t.\tmRNA\t1\t6\t.\t+\t.\tParent=gene1\n')
            output = folder / 'out.gff'
            with self.assertRaisesRegex(ValueError, 'Parent=gene1.*no ID'):
                fixformat.convert_gff(str(gff), str(pep), str(output))
            self.assertFalse(output.exists())

    def test_demo_refuses_to_delete_existing_output(self):
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            launcher = folder / 'hgtstart'
            launcher.write_text('#!/bin/sh\nexit 0\n')
            launcher.chmod(0o755)
            sentinel = folder / 'existing results' / 'keep.txt'
            sentinel.parent.mkdir()
            sentinel.write_text('keep')
            for rel in ('demo/run_demo.sh', 'example/run_example.sh'):
                with self.subTest(script=rel):
                    script = folder / rel
                    script.parent.mkdir(exist_ok=True)
                    shutil.copyfile(ROOT / rel, script)
                    result = subprocess.run(
                        ['/bin/bash', str(script)], capture_output=True, text=True,
                        env=dict(os.environ, HGTSTART_DEMO_OUT=str(sentinel.parent)),
                    )
                    self.assertEqual(result.returncode, 2)
                    self.assertIn('already exists', result.stderr)
                    self.assertEqual(sentinel.read_text(), 'keep')

    def test_download_requires_explicit_url_and_checksum(self):
        with tempfile.TemporaryDirectory() as work:
            dest = Path(work) / 'data'
            result = subprocess.run(
                ['/bin/bash', str(ROOT / 'scripts/download_db.sh'), '--dest', str(dest)],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 2)
            self.assertIn('--sha256', result.stderr)
            self.assertFalse(dest.exists())

    def test_optimized_python_cannot_skip_demo_checks(self):
        runner = (ROOT / 'demo/run_demo.sh').read_text()
        verifier = runner.split("<<'PY'\n", 1)[1].split('\nPY\n', 1)[0]
        with tempfile.TemporaryDirectory() as work:
            result = subprocess.run(
                [sys.executable, '-I', '-', work], input=verifier, capture_output=True,
                text=True, env=dict(os.environ, PYTHONOPTIMIZE='2'),
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('Missing', result.stderr)
            self.assertNotIn('MODES PASSED', result.stdout)
