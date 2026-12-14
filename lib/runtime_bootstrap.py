"""Select only the runtime shipped with this platform's hgtstart bundle."""
import importlib
import importlib.util
import json
import os
from pathlib import Path
import sys


def inside(path, root):
    return os.path.commonpath([os.path.realpath(path), os.path.realpath(root)]) == os.path.realpath(root)


def load(root):
    vendor = Path(root) / 'vendor'
    platform = 'mac' if sys.platform == 'darwin' else 'linux'
    path = vendor / platform / 'runtime.json'
    if not path.is_file():
        raise RuntimeError('Missing bundled runtime manifest: %s. Use the complete %s hgtstart package.' % (path, platform))
    data = json.loads(path.read_text())
    if data.get('schema') != 1:
        raise RuntimeError('Unsupported bundled runtime manifest: ' + str(path))
    required = {'main Python': data['python'], **data['tool_python'], **data['executables']}
    resolved = {}
    for name, relative in required.items():
        p = vendor / relative
        if Path(relative).is_absolute() or '..' in Path(relative).parts or not inside(p, vendor):
            raise RuntimeError('Bundled component points outside vendor/: ' + name)
        if name == 'BUSCO':
            p = Path(root) / 'tools' / 'busco.sh'
        if not p.is_file() or not os.access(p, os.X_OK):
            raise RuntimeError('Missing bundled component %s: %s. Restore the complete hgtstart package.' % (name, p))
        resolved[name] = p
    return data, resolved


def environment(root, python):
    env = os.environ.copy()
    for name in list(env):
        if name in ('PYTHONPATH', 'PYTHONHOME', 'MAFFT_BINARIES', 'BUSCO_CONFIG_FILE', 'LD_PRELOAD', 'LD_LIBRARY_PATH', 'DYLD_LIBRARY_PATH') or name.startswith(('CONDA_', '_CONDA_')):
            env.pop(name, None)
    env['PYTHONNOUSERSITE'] = '1'
    env['PATH'] = os.pathsep.join([str(Path(root) / 'vendor'), str(python.parent), env.get('PATH', '/usr/bin:/bin')])
    env['_HGTSTART_BUNDLED_RUNTIME'] = str(Path(root).resolve())
    return env


def ensure(root, argv):
    data, resolved = load(root)
    python = resolved['main Python']
    # Re-exec before the caller or any compute block imports third-party code.
    # PATH also makes their /usr/bin/env python3 shebang use this interpreter.
    if (os.path.realpath(sys.executable) != os.path.realpath(python)
            or not sys.flags.no_user_site
            or os.environ.get('_HGTSTART_BUNDLED_RUNTIME') != str(Path(root).resolve())
            or os.environ.get('PYTHONPATH') or os.environ.get('PYTHONHOME')):
        os.execve(str(python), [str(python), '-s', str(Path(root) / 'hgtstart')] + list(argv),
                  environment(root, python))
        raise RuntimeError('Bundled Python did not start')
    if list(sys.version_info[:2]) != data['python_version']:
        raise RuntimeError('Bundled Python version does not match runtime.json')
    os.environ.update(environment(root, python))
    modules = {}
    for name in data['modules']:
        spec = importlib.util.find_spec(name)
        origin = spec.origin if spec else None
        if not origin or not inside(origin, Path(root) / 'vendor'):
            raise RuntimeError('Missing bundled Python dependency %s; host/user packages are not a fallback. Restore the complete hgtstart package.' % name)
        modules[name] = origin
    return {'python': sys.executable, 'python_version': sys.version.split()[0],
            'modules': modules, 'components': {n: str(p) for n, p in resolved.items()},
            'user_site_enabled': not bool(sys.flags.no_user_site)}


def check(root, argv):
    result = ensure(root, argv)
    versions = {}
    for name in result['modules']:
        module = importlib.import_module(name)
        versions[name] = str(getattr(module, '__version__', 'imported'))
    import subprocess
    worker = Path(root) / 'lib/query_bmg.py'
    if worker.is_file():
        from profile_search import extensions
        suite = extensions(root)/'hhsuite-3.3.0'
        for name in ('hhsearch', 'hhmake'):
            exe = suite/'bin'/name
            if not inside(exe, Path(root)/'vendor'):
                raise ValueError('Profile tool outside vendor: '+str(exe))
            help_text = subprocess.check_output([exe, '-h'],stderr=subprocess.STDOUT,text=True)
            if '3.3.0' not in help_text:
                raise ValueError('Unexpected HH-suite version: '+str(exe))
            result['components'][name] = str(exe)
            versions[name] = '3.3.0'
        versions['revolutionhtl'] = subprocess.check_output(
            [result['components']['BUSCO Python'], '-I', '-S', worker, '--check-version'],
            text=True).strip()
    nested_src = Path(root) / 'blocks/nestedin13c_src/main.c'
    if nested_src.is_file():
        import vendor_tools
        nested_bin = vendor_tools.find_tool('nestedin13c', root=root)
        result['components']['nestedin13c'] = nested_bin
        versions['nestedin13c'] = subprocess.check_output([nested_bin, '-version'], text=True).strip()
    result['versions'] = versions
    result['status'] = 'ready'
    return result


def has_bundled_runtime(root):
    platform = 'mac' if sys.platform == 'darwin' else 'linux'
    return (Path(root) / 'vendor' / platform / 'runtime.json').is_file()


def _smoke_check_core_tools(components):
    """Execute minimal functional CLI compatibility checks on registered core tools.

    Catches ABI/dylib launch errors, missing Rosetta (`arch -x86_64`) on macOS,
    and CLI-breaking version mismatches such as MUSCLE 5.x rejecting `-in/-out`.
    """
    import subprocess
    import tempfile

    errors = {}
    with tempfile.TemporaryDirectory(prefix='hgtstart_rtcheck_') as td:
        td_p = Path(td)
        if 'muscle' in components:
            in_fa = td_p / 'smoke.fa'
            out_afa = td_p / 'smoke.afa'
            in_fa.write_text('>s1\nMKVLWAALLVTFLAGCQAKVEQAV\n>s2\nMKVLWAALLVTFLAGCQAKVEQAT\n')
            try:
                p = subprocess.run(
                    [components['muscle'], '-in', str(in_fa), '-out', str(out_afa)],
                    capture_output=True, text=True, timeout=15, stdin=subprocess.DEVNULL,
                )
                if p.returncode != 0 or not out_afa.is_file() or out_afa.stat().st_size == 0:
                    detail = (p.stderr or p.stdout or '').strip().splitlines()
                    msg = detail[0] if detail else ('exit %d' % p.returncode)
                    errors['muscle'] = (
                        'MUSCLE 3.8.x `-in/-out` interface failed (%s); '
                        'pin `muscle=3.8.1551` (MUSCLE 5.x `-align` CLI is incompatible)' % msg
                    )
            except (OSError, subprocess.TimeoutExpired, UnicodeError) as exc:
                errors['muscle'] = str(exc)

        if 'trimal' in components:
            aln_fa = td_p / 'aln.fa'
            trim_fa = td_p / 'trim.fa'
            aln_fa.write_text('>s1\nMKVLW-AALLVT\n>s2\nMKVLWAAALLVT\n')
            try:
                p = subprocess.run(
                    [components['trimal'], '-in', str(aln_fa), '-out', str(trim_fa), '-gt', '0.2'],
                    capture_output=True, text=True, timeout=15, stdin=subprocess.DEVNULL,
                )
                if p.returncode != 0 or not trim_fa.is_file() or trim_fa.stat().st_size == 0:
                    detail = (p.stderr or p.stdout or '').strip().splitlines()
                    errors['trimal'] = detail[0] if detail else ('exit %d' % p.returncode)
            except (OSError, subprocess.TimeoutExpired, UnicodeError) as exc:
                errors['trimal'] = str(exc)

        if 'KaKs_Calculator' in components:
            axt = td_p / 'pair.axt'
            kaks_out = td_p / 'pair.kaks'
            axt.write_text('0 q 0 12 s 0 12 + 12\nATGGCCATTGTA\nATGGCTATTGTA\n\n')
            try:
                p = subprocess.run(
                    [components['KaKs_Calculator'], '-i', str(axt), '-o', str(kaks_out), '-m', 'YN'],
                    capture_output=True, text=True, timeout=15, stdin=subprocess.DEVNULL,
                )
                if p.returncode != 0 or not kaks_out.is_file() or kaks_out.stat().st_size == 0:
                    detail = (p.stderr or p.stdout or '').strip().splitlines()
                    errors['KaKs_Calculator'] = detail[0] if detail else ('exit %d' % p.returncode)
            except (OSError, subprocess.TimeoutExpired, UnicodeError) as exc:
                errors['KaKs_Calculator'] = str(exc)

        if 'codonw' in components:
            cds_fa = td_p / 'cds.fa'
            cds_fa.write_text('>g1\nATGGCCATTGTAAATGGGCCGCTGAAAGGGTGCCCGATAG\n')
            cmd = (['arch', '-x86_64'] if sys.platform == 'darwin' else []) + [
                components['codonw'], 'cds.fa', 'cds.out', 'cds.blk',
                '-all_indices', '-nomenu', '-nowarn',
            ]
            try:
                p = subprocess.run(
                    cmd, cwd=str(td_p), input='y\n' * 16,
                    capture_output=True, text=True, timeout=15,
                )
                out_f = td_p / 'cds.out'
                if p.returncode != 0 or not out_f.is_file() or out_f.stat().st_size == 0:
                    detail = (p.stderr or p.stdout or '').strip().splitlines()
                    errors['codonw'] = detail[0] if detail else ('exit %d' % p.returncode)
            except (OSError, subprocess.TimeoutExpired, UnicodeError) as exc:
                errors['codonw'] = str(exc)

    return errors


def check_conda(root):
    """Verify Conda/source installation without requiring multi-GB bundled vendor/ binaries."""
    import subprocess
    root_p = Path(root).resolve()
    platform = 'mac' if sys.platform == 'darwin' else 'linux'
    required_modules = ('numpy', 'scipy', 'matplotlib', 'ete3', 'Bio', 'pandas', 'tables')
    modules = {}
    versions = {}
    for name in required_modules:
        spec = importlib.util.find_spec(name)
        if not spec or not spec.origin:
            raise RuntimeError('Missing Python dependency %s; install via environment.yml' % name)
        modules[name] = spec.origin
        mod = importlib.import_module(name)
        versions[name] = str(getattr(mod, '__version__', 'imported'))
    components = {'main Python': sys.executable}
    nested_src = root_p / 'blocks/nestedin13c_src/main.c'
    if nested_src.is_file():
        import vendor_tools
        nested_bin = vendor_tools.find_tool('nestedin13c', root=root_p)
        components['nestedin13c'] = nested_bin
        versions['nestedin13c'] = subprocess.check_output([nested_bin, '-version'], text=True).strip()
    tool_names = ('diamond', 'mmseqs', 'hmmscan', 'hmmsearch', 'FastTree', 'iqtree',
                  'mafft', 'muscle', 'trimal', 'blastp', 'blastn', 'makeblastdb',
                  'omamer', 'codonw', 'KaKs_Calculator')
    optional_tools = ('treePL', 'famsa')
    path_dirs = [Path(d) for d in os.environ.get('PATH', '').split(os.pathsep) if d]
    missing = []
    missing_optional = []
    unregistered_on_path = []
    for t in tool_names + optional_tools:
        found = None
        # The repository ships a generic omamer launcher even before installation.
        # It cannot run without its platform-specific target in a source checkout.
        candidates = [root_p / 'vendor' / platform / t]
        if t != 'omamer':
            candidates.append(root_p / 'vendor' / t)
        for cand_shim in candidates:
            if cand_shim.is_file() and os.access(cand_shim, os.X_OK):
                found = str(cand_shim)
                break
        if found:
            components[t] = found
        else:
            on_path = any((d / t).is_file() and os.access(d / t, os.X_OK) for d in path_dirs)
            if on_path and t in tool_names:
                unregistered_on_path.append(t)
            if t in tool_names:
                missing.append(t)
            else:
                missing_optional.append(t)

    smoke_errors = _smoke_check_core_tools(components)
    for bad_tool in smoke_errors:
        if bad_tool not in missing:
            missing.append(bad_tool)

    result = {
        'mode': 'conda-source',
        'python': sys.executable,
        'python_version': sys.version.split()[0],
        'modules': modules,
        'components': components,
        'missing_required': missing,
        'missing_optional': missing_optional,
        'versions': versions,
        'status': 'ready' if not missing else 'partial',
    }
    if unregistered_on_path:
        result['unregistered_on_path'] = unregistered_on_path
        result['hint'] = 'Run `bash scripts/install_deps.sh` to register environment tools into vendor/%s/' % platform
    if smoke_errors:
        result['smoke_errors'] = smoke_errors
    return result
