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
if __name__=='__main__':unittest.main()
