"""Whitespace-safe path adapter for NCBI BLAST+ (makeblastdb / blastp / blastn).

NCBI BLAST+ splits `-in`, `-out`, and `-db` arguments on whitespace (treating
spaces as multi-FASTA / multi-DB separators) and fails LMDB initialization when
the database prefix path contains whitespace (e.g. phylum sub-databases like
`sub_Bacteria--Candidatus Kryptoniota.faa` or workspace paths containing spaces).

When paths contain NO whitespace, every helper here is a strict identity no-op
(zero extra files or symlinks, 100% identical CLI arguments). When whitespace is
present in the filename and/or parent directory, a deterministic collision-free
dot-prefixed symlink/prefix (plus an atomic `/tmp` directory symlink bridge if
the parent directory itself contains whitespace) is used transparently while
keeping all BLAST index files physically inside the target directory.
`diamond` and `mmseqs` paths are never touched by this module.
"""
import hashlib
import os
import re
import tempfile
import threading


def has_whitespace(path) -> bool:
    return any(ch.isspace() for ch in str(path))


def _safe_token(name: str) -> str:
    clean = re.sub(r'[^A-Za-z0-9._-]+', '_', name).strip('_') or 'db'
    digest = hashlib.sha256(name.encode('utf-8')).hexdigest()[:10]
    return f'.blastdb_{clean[:96]}_{digest}'


def _dir_without_whitespace(dir_path: str) -> str:
    abs_dir = os.path.abspath(dir_path)
    if not has_whitespace(abs_dir):
        return abs_dir
    base_tmp = None
    for cand in (tempfile.gettempdir(), '/tmp', '/var/tmp'):
        if cand and os.path.isdir(cand) and not has_whitespace(cand):
            base_tmp = cand
            break
    if base_tmp is None:
        raise RuntimeError(
            f'No whitespace-free temporary directory available to bridge BLAST path: {abs_dir}'
        )
    bridge_root = os.path.join(base_tmp, f'.hgtstart_blast_u{os.getuid()}')
    os.makedirs(bridge_root, exist_ok=True)
    key = hashlib.sha256(abs_dir.encode('utf-8')).hexdigest()[:20]
    link_dir = os.path.join(bridge_root, key)
    try:
        if os.path.islink(link_dir) and os.readlink(link_dir) == abs_dir:
            return link_dir
    except OSError:
        pass
    tmp_link = f'{link_dir}.tmp.{os.getpid()}.{threading.get_ident()}'
    try:
        if os.path.lexists(tmp_link):
            os.unlink(tmp_link)
        os.symlink(abs_dir, tmp_link)
        os.replace(tmp_link, link_dir)
    finally:
        if os.path.lexists(tmp_link):
            try:
                os.unlink(tmp_link)
            except OSError:
                pass
    return link_dir


def blast_db_prefix(out_prefix) -> str:
    """Return a whitespace-free `-db` / `-out` prefix for NCBI BLAST+."""
    s = str(out_prefix)
    if not has_whitespace(s):
        return s
    abs_out = os.path.abspath(s)
    parent_dir, base_name = os.path.split(abs_out)
    safe_parent = _dir_without_whitespace(parent_dir)
    safe_base = _safe_token(base_name) if has_whitespace(base_name) else base_name
    return os.path.join(safe_parent, safe_base)


def blast_index_exists(out_prefix, dbtype: str = 'prot') -> bool:
    """Read-only check whether a BLAST+ index exists for `out_prefix`."""
    s = str(out_prefix)
    exts = ('.phr', '.pin', '.pal') if dbtype == 'prot' else ('.nhr', '.nin', '.nal')
    if any(os.path.isfile(s + ext) for ext in exts):
        return True
    if not has_whitespace(s):
        return False
    abs_out = os.path.abspath(s)
    parent_dir, base_name = os.path.split(abs_out)
    safe_base = _safe_token(base_name) if has_whitespace(base_name) else base_name
    local_prefix = os.path.join(parent_dir, safe_base)
    return any(os.path.isfile(local_prefix + ext) for ext in exts)


def prepare_makeblastdb(makeblastdb_bin, in_faa, out_prefix, dbtype: str = 'prot') -> list:
    """Prepare symlinks if needed and return a whitespace-free `makeblastdb` command list."""
    s_in = str(in_faa)
    s_out = str(out_prefix)
    if not has_whitespace(s_in) and not has_whitespace(s_out):
        return [str(makeblastdb_bin), '-in', s_in, '-dbtype', dbtype, '-out', s_out]
    abs_out = os.path.abspath(s_out)
    out_dir = os.path.dirname(abs_out)
    os.makedirs(out_dir, exist_ok=True)
    safe_out = blast_db_prefix(s_out)
    if not has_whitespace(s_in):
        safe_in = s_in
    else:
        abs_in = os.path.abspath(s_in)
        link_name = f'.blastin_{os.path.basename(safe_out).lstrip(".")}.faa'
        link_real = os.path.join(out_dir, link_name)
        target = os.path.basename(abs_in) if os.path.dirname(abs_in) == out_dir else abs_in
        need_link = True
        try:
            if os.path.islink(link_real) and os.readlink(link_real) == target:
                need_link = False
        except OSError:
            pass
        if need_link:
            tmp_link = f'{link_real}.tmp.{os.getpid()}.{threading.get_ident()}'
            try:
                if os.path.lexists(tmp_link):
                    os.unlink(tmp_link)
                os.symlink(target, tmp_link)
                os.replace(tmp_link, link_real)
            finally:
                if os.path.lexists(tmp_link):
                    try:
                        os.unlink(tmp_link)
                    except OSError:
                        pass
        safe_in = os.path.join(_dir_without_whitespace(out_dir), link_name)
    return [str(makeblastdb_bin), '-in', safe_in, '-dbtype', dbtype, '-out', safe_out]
