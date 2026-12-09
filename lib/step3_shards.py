"""Private per-case Step 3 / Step 2 shard workspaces and deterministic global collation.

Eliminates cross-node Lustre lockless append races on shared HGT_treedir.info.txt
(.native.tsv) and nestedin13.log while maintaining backward compatibility with
legacy treedir/HGT_treedir.info.txt and .shard_work layouts.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile

try:
    from . import native_assessability
except ImportError:  # command-line callers put lib itself on sys.path
    import native_assessability

_KNOWN_STEM_SUFFIXES = ('_dir', '_thin', '_middle', '_fat')
DEFAULT_INFO_HEADER = (
    '#GeneName\trole\tDonorNode\tDNtime\tReceptorNode\tRNtime\t'
    'MMSH_OUT\tMMSH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel'
)


def hgt_stem(dirpath: str | os.PathLike) -> str:
    base = os.path.basename(str(dirpath).rstrip('/'))
    for suf in _KNOWN_STEM_SUFFIXES:
        if base.endswith(suf):
            return base[:-len(suf)]
    return base


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix='.' + path.name + '.', dir=str(path.parent))
    try:
        with os.fdopen(fd, 'w') as stream:
            stream.write(text)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def prepare_step3_shard_workspace(
    workdir: str | os.PathLike,
    tree_filenames,
    case_id: int,
    source_treedir: str | os.PathLike | None = None,
):
    """Create an isolated per-case workspace `<workdir>/.step3_shards/case<id>/`.

    Returns `(shard_root, case_treedir, n_linked)`.
    `nestedin13c` invoked with `-dir <case_treedir>` writes `HGT_case<id>.info.txt`,
    `HGT_case<id>.info.txt.native.tsv`, `treedir*.From*.trees`, and `nestedin13.log*`
    exclusively inside `shard_root` with zero cross-shard shared file writes.
    """
    workdir_abs = os.path.abspath(workdir)
    src_td = os.path.abspath(source_treedir or os.path.join(workdir_abs, 'treedir'))
    shard_root = os.path.join(workdir_abs, '.step3_shards', 'case%d' % int(case_id))
    if os.path.lexists(shard_root):
        if os.path.islink(shard_root) or os.path.isfile(shard_root):
            os.unlink(shard_root)
        else:
            shutil.rmtree(shard_root)
    case_td = os.path.join(shard_root, 'treedir')
    os.makedirs(case_td, exist_ok=True)

    for ctx_name in ('Database_sequences_id.txt', 'Query_sequences_id.txt', 'filesdir', 'blastdir', 'alignmentdir', '_nesteddb'):
        ctx_src = os.path.join(workdir_abs, ctx_name)
        if os.path.exists(ctx_src):
            os.symlink(ctx_src, os.path.join(shard_root, ctx_name))

    n_linked = 0
    for tf in sorted(tree_filenames):
        src_tree = os.path.join(src_td, tf)
        if not os.path.isfile(src_tree):
            alt_tree = os.path.join(src_td, 'case%d' % int(case_id), tf)
            if os.path.isfile(alt_tree):
                src_tree = alt_tree
            else:
                continue
        os.symlink(src_tree, os.path.join(case_td, tf))
        n_linked += 1
    return shard_root, case_td, n_linked


def _discover_shard_base(workpath: Path) -> Path | None:
    for holder in ('.step3_shards', '.shard_work'):
        cand = workpath / holder
        if cand.is_dir():
            has_cases = any(
                p.is_dir() and p.name.startswith('case') and p.name[4:].isdigit()
                for p in cand.iterdir()
            )
            if has_cases:
                return cand
    return None


def _shard_signature(sbase: Path, cids: list[int]) -> list:
    sig = []
    for cid in cids:
        sroot = sbase / ('case%d' % cid)
        if not sroot.is_dir():
            sig.append([cid, None, None, None, None])
            continue
        p_info = sroot / ('HGT_case%d.info.txt' % cid)
        p_nat = sroot / ('HGT_case%d.info.txt.native.tsv' % cid)
        st_i = p_info.stat() if p_info.is_file() else None
        st_n = p_nat.stat() if p_nat.is_file() else None
        sig.append([
            cid,
            st_i.st_size if st_i else -1,
            st_i.st_mtime_ns if st_i else -1,
            st_n.st_size if st_n else -1,
            st_n.st_mtime_ns if st_n else -1,
        ])
    return sig


def _clear_stale_annotation_caches(workpath: Path, work_name: str) -> None:
    for suffix in (
        '.info.annotation.txt',
        '.info.annotation.unfiltered.txt',
        '.info.nested_candidates.txt',
    ):
        (workpath / ('HGT_%s%s' % (work_name, suffix))).unlink(missing_ok=True)


def collate_step3_shards(
    workdir: str | os.PathLike,
    case_n: int = 0,
    allow_incomplete: bool = False,
) -> dict:
    """Deterministically merge per-case nestedin13c outputs in `case 1..N` order.

    Writes `<workdir>/HGT_<stem>.info.txt` and `<workdir>/HGT_<stem>.info.txt.native.tsv`.
    Falls back to legacy `<workdir>/treedir/HGT_treedir.info.txt(.native.tsv)` when no
    isolated shard directory exists and global info is missing/empty.
    """
    workpath = Path(workdir).resolve()
    work_name = hgt_stem(workpath)
    info_out = workpath / ('HGT_%s.info.txt' % work_name)
    native_out = workpath / ('HGT_%s.info.txt.native.tsv' % work_name)

    sbase = _discover_shard_base(workpath)
    if sbase is None:
        if (workpath / native_assessability.SHARD).is_file() or (
            not allow_incomplete and any(workpath.glob('*.assessability.tsv'))
        ):
            native_assessability.verify_layout(workpath, 0)
        legacy_info = workpath / 'treedir' / 'HGT_treedir.info.txt'
        legacy_nat = workpath / 'treedir' / 'HGT_treedir.info.txt.native.tsv'
        if (not info_out.is_file() or info_out.stat().st_size == 0) and legacy_info.is_file() and legacy_info.stat().st_size > 0:
            _atomic_write_text(info_out, legacy_info.read_text())
            if legacy_nat.is_file() and legacy_nat.stat().st_size > 0:
                _atomic_write_text(native_out, legacy_nat.read_text())
            _clear_stale_annotation_caches(workpath, work_name)
            return {'mode': 'legacy_treedir', 'collated': True, 'cases': 0}
        return {'mode': 'none', 'collated': False, 'cases': 0}

    if case_n and int(case_n) > 0:
        cids = list(range(1, int(case_n) + 1))
    else:
        cids = sorted(
            int(p.name[4:])
            for p in sbase.iterdir()
            if p.is_dir() and p.name.startswith('case') and p.name[4:].isdigit()
        )

    has_assessment_artifacts = any(
        (sbase / ('case%d' % cid) / native_assessability.SHARD).is_file()
        or any((sbase / ('case%d' % cid)).glob('*.assessability.tsv'))
        for cid in cids
        if (sbase / ('case%d' % cid)).is_dir()
    )
    if has_assessment_artifacts and (
        not allow_incomplete
        or all((sbase / ('case%d' % cid) / native_assessability.SHARD).is_file() for cid in cids)
    ):
        native_assessability.collate(workpath, sbase, cids)
    receipt_path = sbase / '.collated.json'
    cur_sig = _shard_signature(sbase, cids)
    if receipt_path.is_file() and info_out.is_file():
        try:
            rec = json.loads(receipt_path.read_text())
            if (
                rec.get('work_name') == work_name
                and rec.get('shard_signature') == cur_sig
                and rec.get('info_sha256') == _sha256_file(info_out)
                and (
                    (rec.get('native_sha256') is None and not native_out.exists())
                    or (native_out.is_file() and rec.get('native_sha256') == _sha256_file(native_out))
                )
            ):
                return {
                    'mode': sbase.name,
                    'collated': False,
                    'up_to_date': True,
                    'cases': len(cids),
                    'info_rows': rec.get('info_rows', 0),
                    'native_rows': rec.get('native_rows', 0),
                }
        except (OSError, ValueError, KeyError):
            pass

    # O(1)-memory streaming collation: detect headers first, then stream rows directly to disk with incremental SHA256.
    info_header = DEFAULT_INFO_HEADER
    native_header = None
    valid_cids = []
    for cid in cids:
        sroot = sbase / ('case%d' % cid)
        if not sroot.is_dir():
            if allow_incomplete:
                continue
            raise RuntimeError('Missing isolated step3 shard directory for case %d: %s' % (cid, sroot))
        valid_cids.append(cid)
        p_info = sroot / ('HGT_case%d.info.txt' % cid)
        if p_info.is_file():
            with p_info.open() as f:
                for raw in f:
                    if raw.startswith('#'):
                        info_header = raw.rstrip('\n')
                        break
        if native_header is None:
            p_nat = sroot / ('HGT_case%d.info.txt.native.tsv' % cid)
            if p_nat.is_file():
                with p_nat.open() as f:
                    for raw in f:
                        if raw.startswith('#'):
                            native_header = raw.rstrip('\n')
                            break

    info_tmp = info_out.with_name(info_out.name + '.tmp')
    nat_tmp = native_out.with_name(native_out.name + '.tmp')
    info_hash = hashlib.sha256()
    nat_hash = hashlib.sha256()
    n_info_rows = 0
    n_native_rows = 0

    with info_tmp.open('wb') as fout:
        hb = (info_header + '\n').encode()
        fout.write(hb); info_hash.update(hb)
        for cid in valid_cids:
            p_info = sbase / ('case%d' % cid) / ('HGT_case%d.info.txt' % cid)
            if not p_info.is_file():
                continue
            with p_info.open('rb') as f:
                for raw in f:
                    s = raw.strip()
                    if not s or s.startswith(b'#'):
                        continue
                    out_b = raw.rstrip(b'\r\n') + b'\n'
                    fout.write(out_b); info_hash.update(out_b)
                    n_info_rows += 1
    os.replace(info_tmp, info_out)

    native_sha = None
    if native_header is not None:
        with nat_tmp.open('wb') as nout:
            hb = (native_header + '\n').encode()
            nout.write(hb); nat_hash.update(hb)
            for cid in valid_cids:
                p_nat = sbase / ('case%d' % cid) / ('HGT_case%d.info.txt.native.tsv' % cid)
                if not p_nat.is_file():
                    continue
                with p_nat.open('rb') as f:
                    for raw in f:
                        s = raw.strip()
                        if not s or s.startswith(b'#'):
                            continue
                        out_b = raw.rstrip(b'\r\n') + b'\n'
                        nout.write(out_b); nat_hash.update(out_b)
                        n_native_rows += 1
        os.replace(nat_tmp, native_out)
        native_sha = nat_hash.hexdigest()
    else:
        native_out.unlink(missing_ok=True)

    _clear_stale_annotation_caches(workpath, work_name)

    receipt = {
        'schema': 1,
        'work_name': work_name,
        'cases': len(cids),
        'info_rows': n_info_rows,
        'native_rows': n_native_rows,
        'info_sha256': info_hash.hexdigest(),
        'native_sha256': native_sha,
        'shard_signature': cur_sig,
    }
    _atomic_write_text(receipt_path, json.dumps(receipt, sort_keys=True, indent=2) + '\n')
    return {
        'mode': sbase.name,
        'collated': True,
        'up_to_date': True,
        'cases': len(cids),
        'info_rows': n_info_rows,
        'native_rows': n_native_rows,
    }
