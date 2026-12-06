import ast
import importlib.machinery
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
import vendor_tools as vt

class VendorOnlyTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);self.platform='mac' if sys.platform=='darwin' else 'linux'

    def executable(self,path,text='#!/bin/sh\necho bundled\n'):
        path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text);path.chmod(0o755);return path

    def test_host_tool_is_never_consulted(self):
        host=self.executable(self.root/'host/mmseqs')
        with patch.dict(os.environ,{'PATH':str(host.parent)}),patch.object(shutil,'which',side_effect=AssertionError('PATH lookup forbidden')):
            with self.assertRaisesRegex(FileNotFoundError,'fallback is disabled'):vt.find_tool('mmseqs',self.root)
            bundled=self.executable(self.root/'vendor'/self.platform/'mmseqs')
            self.assertEqual(subprocess.check_output([vt.find_tool('mmseqs',self.root)],text=True).strip(),'bundled')

    def test_external_absolute_and_symlink_rejected(self):
        host=self.executable(self.root/'host/mmseqs')
        with self.assertRaisesRegex(FileNotFoundError,'must belong'):vt.find_tool(str(host),self.root)
        link=self.root/'vendor'/self.platform/'mmseqs';link.parent.mkdir(parents=True);link.symlink_to(host)
        with self.assertRaisesRegex(FileNotFoundError,'must belong'):vt.find_tool('mmseqs',self.root)

    def test_internal_symlink_and_bundled_hmmer_auxiliary(self):
        tool=self.executable(self.root/'vendor'/self.platform/'realmm')
        link=tool.with_name('mmseqs');link.symlink_to(tool.name)
        self.assertEqual(vt.find_tool('mmseqs',self.root),str(link))
        hmm=self.executable(self.root/'vendor'/self.platform/'busco_env/bin/hmmpress')
        self.assertEqual(vt.find_tool('hmmpress',self.root),str(hmm))

    def test_all_analysis_resolvers_reject_host_fallback(self):
        files={'blocks/buildhog':'find_tool','blocks/buildtree':'find_tool','blocks/inferHGT':'find_tool',
               'blocks/timeHGT':'find_tool','lib/ex_search.py':'find_tool','lib/ex_step2.py':'_tool',
               'blocks/annotate':'find_omamer','blocks/compare':'_find_hmmscan','blocks/intron':'_ensure_blastn'}
        with patch.object(vt,'ROOT',self.root),patch.object(shutil,'which',return_value='/host/tool'):
            for file,fn in files.items():
                with self.subTest(file=file):
                    # Execute the real resolver body without importing unrelated plotting libraries.
                    node=next(n for n in ast.parse((ROOT/file).read_text()).body if isinstance(n,ast.FunctionDef) and n.name==fn)
                    env={'os':os,'sys':sys,'__file__':str(ROOT/file),'BASE_DIR':self.root}
                    exec(compile(ast.Module(body=[node],type_ignores=[]),file,'exec'),env)
                    args=('mmseqs',self.root) if fn=='_tool' else ('mmseqs',) if fn=='find_tool' else ()
                    with self.assertRaises(FileNotFoundError):env[fn](*args)

    def test_wrappers_do_not_use_host_python_when_bundle_missing(self):
        fake=self.executable(self.root/'host/python3','#!/bin/sh\necho HOST_USED\nexit 0\n')
        for tool in ('busco.sh','omamer'):
            directory = 'tools' if tool == 'busco.sh' else 'vendor'
            wrapper = self.root / directory / tool
            wrapper.parent.mkdir(exist_ok=True)
            shutil.copy2(ROOT / directory / tool, wrapper)
            result=subprocess.run(['/bin/bash',str(wrapper),'--version'],env={'PATH':str(fake.parent),'PYTHONPATH':'/external','PYTHONHOME':'/external'},capture_output=True,text=True)
            self.assertNotEqual(result.returncode,0);self.assertIn('host fallback disabled',result.stderr);self.assertNotIn('HOST_USED',result.stdout)

    def test_database_helpers_dispatch_once_after_resolving_tools(self):
        for name in ('build_ex_family_db.py','build_ex_search.py','build_ex_variant.py','build_ex_profiles.py'):
            tree=ast.parse((ROOT/'tools'/name).read_text())
            for node in ast.walk(tree):
                if isinstance(node,ast.For) and isinstance(node.target,ast.Name) and node.target.id=='tool_name':
                    self.assertFalse(any(isinstance(n,ast.Dict) for n in ast.walk(node)),name)

    def test_scientific_which_fallbacks_absent(self):
        allowed={'bsub','bjobs','top','cc'}
        for folder in ('lib','blocks','callers','tools'):
            for path in (ROOT/folder).glob('*'):
                if not path.is_file() or path.suffix not in ('','.py'):continue
                tree=ast.parse(path.read_text())
                for n in ast.walk(tree):
                    if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and n.func.attr=='which':
                        self.assertTrue(n.args and isinstance(n.args[0],ast.Constant) and n.args[0].value in allowed,str(path))

    def test_search_receipt_runs_bundled_zero_hit_and_rejects_host_path(self):
        import search_cases as sc
        tool=self.executable(self.root/'vendor'/self.platform/'diamond','#!/bin/sh\nprintf "# successful zero hits\\n" > "$2"\n')
        query=self.root/'q.faa';query.write_text('>q\nMAV\n')
        db=self.root/'db';db.write_text('fixture')
        with patch.object(sc,'ROOT',self.root):
            m=sc.manifest_for(query,[str(tool),'{query}','{output}'],[db],1,1)
            mp=self.root/'manifest.json';mp.write_text(json.dumps(m))
            sc.worker(mp,1)
            self.assertEqual(sc.verify_case(mp,1)['status'],'DONE')
            host=self.executable(self.root/'host/diamond')
            m['tool']['path']=str(host);mp.write_text(json.dumps(m))
            with self.assertRaisesRegex(FileNotFoundError,'must belong'):sc.worker(mp,1)

if __name__=='__main__':unittest.main()
