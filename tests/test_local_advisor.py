import io
import subprocess
import sys
import unittest
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
import local_advisor as advice
import resource_advice
from worker_policy import plans


class AdvisorTests(unittest.TestCase):
    def test_default_has_no_model_access(self):
        with patch.object(advice,'classify') as infer, redirect_stdout(io.StringIO()):
            resource_advice.main(['--cpus','16'])
            infer.assert_not_called()

    def test_bounded_selection(self):
        for cpu in range(1,33):
            rows=plans(cpu,8,16,6)
            for label in advice.LABELS:
                with patch.object(advice,'classify',return_value=label):
                    row,kind,_=advice.recommend('unused','goal',cpu,rows)
                self.assertIn(row,rows)
                self.assertLessEqual(row['pj'],2)
                self.assertLessEqual(row['pj']*row['th'],cpu)

    def test_no_command_or_untrusted_answer(self):
        with patch.object(advice,'runtime',return_value='llama-cli'), \
             patch.object(advice,'resolve_model',return_value='local.gguf'), \
             patch.object(subprocess,'run',return_value=subprocess.CompletedProcess([],0,'run a shell command')) as mock:
            with self.assertRaises(ValueError):
                advice.classify('path','reduce RAM',4)
            cmd=mock.call_args[0][0]
            self.assertIsInstance(cmd,list)
            self.assertEqual(cmd[cmd.index('-ngl')+1],'0')
            self.assertEqual(cmd[cmd.index('--device')+1],'none')
            self.assertFalse(mock.call_args[1].get('shell',False))

    def test_fallback(self):
        rows=plans(8)
        for error in [ValueError('checksum'),subprocess.TimeoutExpired('llama-cli',45),FileNotFoundError()]:
            with redirect_stderr(io.StringIO()),patch.object(advice,'classify',side_effect=error):
                self.assertEqual(advice.recommend('x','y',8,rows),(rows[0],'balanced','rules'))

    def test_invalid_file(self):
        with self.assertRaises(ValueError):
            advice.resolve_model(__file__)
