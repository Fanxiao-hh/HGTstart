import importlib.util,json,os,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
import runtime_bootstrap as rb
class Reexec(Exception):pass
class BundleTests(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name);self.vendor=self.root/'vendor';(self.vendor/'linux').mkdir(parents=True)
  self.py=self.vendor/'linux/python';self.py.write_text('fake interpreter');self.py.chmod(0o755)
  self.m={'schema':1,'platform':'linux','python':'linux/python','python_version':list(sys.version_info[:2]),'tool_python':{},'executables':{},'modules':[]};self.save()
 def tearDown(self):self.tmp.cleanup()
 def save(self):(self.vendor/'linux/runtime.json').write_text(json.dumps(self.m))
 def test_missing_manifest_is_actionable(self):
  (self.vendor/'linux/runtime.json').unlink()
  with patch.object(sys,'platform','linux'),self.assertRaisesRegex(RuntimeError,'complete linux hgtstart package'):rb.load(self.root)
 def test_external_interpreter_symlink_rejected(self):
  self.py.unlink();self.py.symlink_to(sys.executable)
  with patch.object(sys,'platform','linux'),self.assertRaisesRegex(RuntimeError,'outside vendor'):rb.load(self.root)
 def test_parent_component_rejected(self):
  self.m['executables']={'diamond':'../diamond'};self.save()
  with patch.object(sys,'platform','linux'),self.assertRaisesRegex(RuntimeError,'outside vendor'):rb.load(self.root)
 def test_missing_tool_never_falls_back_to_path(self):
  self.m['executables']={'diamond':'linux/missing'};self.save()
  with patch.object(sys,'platform','linux'),self.assertRaisesRegex(RuntimeError,'Missing bundled component diamond'):rb.load(self.root)
 def test_environment_isolates_python_and_preserves_user_options(self):
  with patch.dict(os.environ,{'PATH':'/untrusted/bin','PYTHONPATH':'/bad','PYTHONHOME':'/bad','CONDA_PREFIX':'/bad','OMP_NUM_THREADS':'2'},clear=True):e=rb.environment(self.root,self.py)
  self.assertNotIn('PYTHONPATH',e);self.assertNotIn('PYTHONHOME',e);self.assertNotIn('CONDA_PREFIX',e);self.assertEqual(e['OMP_NUM_THREADS'],'2');self.assertEqual(e['PYTHONNOUSERSITE'],'1');self.assertTrue(e['PATH'].startswith(str(self.vendor)+':'+str(self.py.parent)+':'))
 def test_reexec_preserves_spaces_and_arguments(self):
  argv=['-mode','multiseqs','-fl','/space dir/input.fa','-case','128']
  with patch.object(sys,'platform','linux'),patch.object(os,'execve',side_effect=Reexec) as ex,self.assertRaises(Reexec):rb.ensure(self.root,argv)
  self.assertEqual(ex.call_args.args[1],[str(self.py),'-s',str(self.root/'hgtstart')]+argv)
 def test_system_dependency_is_rejected(self):
  from types import SimpleNamespace
  self.m['modules']=['numpy'];self.save()
  with patch.object(sys,'platform','linux'),patch.object(sys,'executable',str(self.py)),patch.object(sys,'flags',SimpleNamespace(no_user_site=1, utf8_mode=sys.flags.utf8_mode)),patch.dict(os.environ,{'_HGTSTART_BUNDLED_RUNTIME':str(self.root.resolve())},clear=True),patch.object(importlib.util,'find_spec',return_value=SimpleNamespace(origin='/usr/lib/numpy/__init__.py')),self.assertRaisesRegex(RuntimeError,'host/user packages are not a fallback'):rb.ensure(self.root,[])


class CondaRuntimeCheckTests(unittest.TestCase):
 def setUp(self):
  self.tmp = tempfile.TemporaryDirectory()
  self.root = Path(self.tmp.name)
  self.platform = 'mac' if sys.platform == 'darwin' else 'linux'
  self.vdir = self.root / 'vendor' / self.platform
  self.vdir.mkdir(parents=True)

 def tearDown(self):
  self.tmp.cleanup()

 def _write_exe(self, path, body):
  path.parent.mkdir(parents=True, exist_ok=True)
  path.write_text(body)
  path.chmod(0o755)
  return path

 def _populate_valid_core_shims(self):
  simple_tools = ('diamond', 'mmseqs', 'hmmscan', 'hmmsearch', 'FastTree', 'iqtree',
                  'mafft', 'blastp', 'blastn', 'makeblastdb', 'omamer')
  for t in simple_tools:
   self._write_exe(self.vdir / t, '#!/bin/sh\nexit 0\n')
  self._write_exe(
   self.vdir / 'muscle',
   '#!/bin/sh\n'
   'if [ "$1" != "-in" ] || [ "$3" != "-out" ]; then echo "Unknown option" >&2; exit 1; fi\n'
   'cp "$2" "$4"\n'
  )
  self._write_exe(
   self.vdir / 'trimal',
   '#!/bin/sh\n'
   'if [ "$1" != "-in" ] || [ "$3" != "-out" ]; then exit 1; fi\n'
   'cp "$2" "$4"\n'
  )
  self._write_exe(
   self.vdir / 'KaKs_Calculator',
   '#!/bin/sh\n'
   'if [ "$1" != "-i" ] || [ "$3" != "-o" ]; then exit 1; fi\n'
   'printf "Sequence\\tMethod\\tKa\\tKs\\tKa/Ks\\npair\\tYN\\t0.1\\t0.5\\t0.2\\n" > "$4"\n'
  )
  self._write_exe(
   self.vdir / 'codonw',
   '#!/bin/sh\n'
   'printf "title\\tNc\\ng1\\t48.2\\n" > "$2"\n'
  )

 def _mock_modules(self):
  from types import SimpleNamespace
  fake_spec = SimpleNamespace(origin='/opt/conda/lib/site-packages/pkg/__init__.py')
  fake_mod = SimpleNamespace(__version__='1.0')
  return (
   patch.object(importlib.util, 'find_spec', return_value=fake_spec),
   patch.object(rb.importlib, 'import_module', return_value=fake_mod),
  )

 def test_ready_when_all_15_core_tools_pass_smoke_checks(self):
  self._populate_valid_core_shims()
  p_spec, p_imp = self._mock_modules()
  with p_spec, p_imp:
   res = rb.check_conda(self.root)
  self.assertEqual(res['status'], 'ready')
  self.assertEqual(res['missing_required'], [])
  self.assertEqual(set(res['missing_optional']), {'treePL', 'famsa'})

 def test_missing_trimal_or_codonw_or_kaks_marks_partial(self):
  for required_name in ('trimal', 'codonw', 'KaKs_Calculator'):
   with self.subTest(missing=required_name):
    self._populate_valid_core_shims()
    (self.vdir / required_name).unlink()
    p_spec, p_imp = self._mock_modules()
    with p_spec, p_imp, patch.dict(os.environ, {'PATH': '/usr/bin:/bin'}):
     res = rb.check_conda(self.root)
    self.assertEqual(res['status'], 'partial')
    self.assertIn(required_name, res['missing_required'])

 def test_muscle5_incompatible_cli_marks_partial(self):
  self._populate_valid_core_shims()
  self._write_exe(
   self.vdir / 'muscle',
   '#!/bin/sh\necho "Invalid command line: Unknown option in" >&2\nexit 1\n'
  )
  p_spec, p_imp = self._mock_modules()
  with p_spec, p_imp:
   res = rb.check_conda(self.root)
  self.assertEqual(res['status'], 'partial')
  self.assertIn('muscle', res['missing_required'])
  self.assertIn('muscle', res.get('smoke_errors', {}))
  self.assertIn('muscle=3.8.1551', res['smoke_errors']['muscle'])

 def test_unlinked_path_tool_is_not_treated_as_registered(self):
  self._populate_valid_core_shims()
  (self.vdir / 'trimal').unlink()
  ext_bin = self.root / 'ext_bin'
  self._write_exe(ext_bin / 'trimal', '#!/bin/sh\nexit 0\n')
  p_spec, p_imp = self._mock_modules()
  with p_spec, p_imp, patch.dict(os.environ, {'PATH': str(ext_bin)}):
   res = rb.check_conda(self.root)
  self.assertEqual(res['status'], 'partial')
  self.assertIn('trimal', res['missing_required'])
  self.assertIn('trimal', res.get('unregistered_on_path', []))

 def test_generic_omamer_launcher_requires_platform_target(self):
  self._populate_valid_core_shims()
  (self.vdir / 'omamer').unlink()
  self._write_exe(self.root / 'vendor' / 'omamer', '#!/bin/sh\nexit 1\n')
  p_spec, p_imp = self._mock_modules()
  with p_spec, p_imp:
   res = rb.check_conda(self.root)
  self.assertEqual(res['status'], 'partial')
  self.assertIn('omamer', res['missing_required'])

 def test_tool_timeout_is_reported_as_incomplete(self):
  import subprocess
  with patch.object(subprocess, 'run', side_effect=subprocess.TimeoutExpired('tool', 15)):
   errors = rb._smoke_check_core_tools({x: x for x in ('muscle', 'trimal', 'KaKs_Calculator', 'codonw')})
  self.assertEqual(set(errors), {'muscle', 'trimal', 'KaKs_Calculator', 'codonw'})


if __name__=='__main__':unittest.main()
