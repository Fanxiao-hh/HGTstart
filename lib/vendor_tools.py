"""Resolve scientific executables only inside this hgtstart's vendor bundle."""
import fcntl
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
_NESTED_CACHE = {}
_NESTED_SOURCES = ('main.c', 'util.c', 'newick.c', 'taxonomy.c', 'hgt.c', 'phylo.c')
_NESTED_HEADERS = ('nestedin13.h', 'phylo.h')


def _probe_nestedin13c(exe_path):
    try:
        p = subprocess.run([str(exe_path), '-version'], capture_output=True, text=True, timeout=10)
        return p.returncode == 0, (p.stderr or p.stdout or '').strip()
    except OSError as exc:
        return False, str(exc)


def _ensure_runnable_nestedin13c(executable, root):
    key = str(executable.resolve())
    cached = _NESTED_CACHE.get(key)
    if cached and os.path.isfile(cached) and os.access(cached, os.X_OK):
        return cached
    ok, err_detail = _probe_nestedin13c(executable)
    if ok:
        _NESTED_CACHE[key] = str(executable)
        return str(executable)

    # Prebuilt binary failed to launch on this host (e.g. GLIBC_2.34 ABI mismatch on RHEL 8 GLIBC 2.28).
    # Compile bundled C11 sources in blocks/nestedin13c_src/ into ~/.cache/hgtstart/native/.
    src_dir = Path(root).resolve() / 'blocks' / 'nestedin13c_src'
    if not all((src_dir / s).is_file() for s in _NESTED_SOURCES + _NESTED_HEADERS):
        raise RuntimeError(
            'Bundled nestedin13c cannot execute on this host (%s) and C sources are missing at %s'
            % (err_detail, src_dir)
        )
    h = hashlib.sha256()
    for fn in _NESTED_SOURCES + _NESTED_HEADERS:
        h.update(fn.encode())
        h.update(b'\0')
        h.update((src_dir / fn).read_bytes())
        h.update(b'\0')
    uname = os.uname()
    libc_ver = ''
    if hasattr(os, 'confstr') and hasattr(os, 'confstr_names') and 'CS_GNU_LIBC_VERSION' in os.confstr_names:
        try:
            libc_ver = os.confstr('CS_GNU_LIBC_VERSION') or ''
        except (OSError, ValueError):
            libc_ver = ''
    h.update(('%s|%s|%s' % (uname.sysname, uname.machine, libc_ver)).encode())
    digest16 = h.hexdigest()[:16]

    cache_root = Path(os.environ.get('HGTSTART_NATIVE_CACHE') or (Path.home() / '.cache' / 'hgtstart' / 'native'))
    cache_root.mkdir(parents=True, exist_ok=True)
    cached_bin = cache_root / ('nestedin13c_' + digest16)
    if cached_bin.is_file() and os.access(cached_bin, os.X_OK):
        ok_cached, _ = _probe_nestedin13c(cached_bin)
        if ok_cached:
            _NESTED_CACHE[key] = str(cached_bin)
            return str(cached_bin)

    lock_path = cache_root / ('.nestedin13c_%s.lock' % digest16)
    with open(lock_path, 'a+') as lf:
        fcntl.flock(lf.fileno(), fcntl.LOCK_EX)
        if cached_bin.is_file() and os.access(cached_bin, os.X_OK):
            ok_cached, _ = _probe_nestedin13c(cached_bin)
            if ok_cached:
                _NESTED_CACHE[key] = str(cached_bin)
                return str(cached_bin)
        cc = shutil.which('cc')
        if not cc:
            raise RuntimeError(
                'Bundled nestedin13c failed on this host (%s) and no local C compiler (`cc`) is available'
                % err_detail
            )
        tmp_bin = cache_root / ('.nestedin13c_%s.tmp.%d' % (digest16, os.getpid()))
        cmd = [
            cc, '-O2', '-std=gnu11', '-D_GNU_SOURCE',
            *[str(src_dir / s) for s in _NESTED_SOURCES],
            '-o', str(tmp_bin), '-lm', '-lpthread',
        ]
        comp = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        if comp.returncode != 0:
            tmp_bin.unlink(missing_ok=True)
            raise RuntimeError(
                'Failed to compile nestedin13c fallback via `%s`: %s'
                % (' '.join(cmd), (comp.stderr or comp.stdout or '').strip())
            )
        os.chmod(tmp_bin, 0o755)
        ok_built, built_err = _probe_nestedin13c(tmp_bin)
        if not ok_built:
            tmp_bin.unlink(missing_ok=True)
            raise RuntimeError('Compiled nestedin13c fallback failed self-test: ' + built_err)
        os.replace(tmp_bin, cached_bin)
        _NESTED_CACHE[key] = str(cached_bin)
        return str(cached_bin)


def require_tool_path(path, root=None):
    root_p = Path(root or ROOT).resolve()
    vendor = (root_p / 'vendor').resolve()
    platform = 'mac' if sys.platform == 'darwin' else 'linux'
    bundled_nested = (root_p / 'blocks' / 'native' / platform / 'nestedin13c').resolve()
    path = Path(path)
    resolved = path.resolve()
    if path.is_absolute() and resolved == bundled_nested and resolved.is_file() and os.access(resolved, os.X_OK):
        return _ensure_runnable_nestedin13c(resolved, root_p)
    if not path.is_absolute() or vendor not in resolved.parents:
        raise FileNotFoundError('Executable must belong to this hgtstart vendor: ' + str(path))
    if not resolved.is_file() or not os.access(resolved, os.X_OK):
        raise FileNotFoundError('Missing executable in vendor: ' + str(path))
    return str(path)


def find_tool(name, root=None):
    root = Path(root or ROOT).absolute()
    if Path(name).name != name or name in ('.', '..'):
        return require_tool_path(name, root)
    platform = 'mac' if sys.platform == 'darwin' else 'linux'
    if name == 'nestedin13c':
        executable = root / 'blocks' / 'native' / platform / 'nestedin13c'
        if executable.resolve() != root.resolve() / 'blocks' / 'native' / platform / 'nestedin13c' or not executable.is_file() or not os.access(executable, os.X_OK):
            raise FileNotFoundError('Missing release-specific native direction executable: ' + str(executable))
        return _ensure_runnable_nestedin13c(executable, root)
    if name in ('hhsearch', 'hhmake', 'cstranslate'):
        from profile_search import extensions
        return require_tool_path(extensions(root)/'hhsuite-3.3.0'/'bin'/name, root)
    candidates = [root / 'vendor' / platform / name, root / 'vendor' / name]
    if name in ('hmmpress', 'hmmbuild'):
        candidates.append(root / 'vendor' / platform / 'busco_env' / 'bin' / name)
    for path in candidates:
        if path.exists():
            # A broken or escaping bundle entry is an error, never a host fallback.
            if path.is_file() and os.access(path, os.X_OK):
                return require_tool_path(path, root)
    raise FileNotFoundError('Missing bundled tool %s; expected %s. PATH/Conda fallback is disabled.'
                            % (name, ', '.join(map(str, candidates))))
