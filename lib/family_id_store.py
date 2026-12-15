"""100% lossless, SHA256-verified shared family base + per-unit micro-delta codec (dev19.11.5).

Eliminates the 666 MB/unit ID-table duplication across giant orthology-split families
(e.g. 80,000+ units in Bacteria 495 case 1..3 -> < 1 GiB total instead of ~50 TiB)
while guaranteeing 100.000% byte-for-byte, line-order-preserving reversibility
(`SHA256(reconstruct) == SHA256(original)`) for both `primary.tsv` and
`Database_sequences_id.txt`.
"""
from __future__ import annotations

import fcntl
from functools import lru_cache
import gzip
import hashlib
import json
import os
from pathlib import Path
import tempfile
from typing import Dict, Iterable, List, Optional, Sequence, Tuple
import zlib

BASE_GZ_NAME = 'shared_id_base.gz'
BASE_META_NAME = 'shared_id_base.json'
BASE_LOCK_NAME = 'shared_id_base.lock'
UNIT_DELTA_NAME = 'id_tables.delta.gz'
SCHEMA_VERSION = 1


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _atomic_write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix='.' + path.name + '.', dir=str(path.parent))
    try:
        with os.fdopen(fd, 'wb') as fh:
            fh.write(data)
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            try:
                os.unlink(tmp)
            except OSError:
                pass


def ensure_family_base(fam_root: Path, seed_bytes: bytes) -> dict:
    """Create `<fam_root>/shared_id_base.gz` + `.json` once (write-once under flock)."""
    fam_root = Path(fam_root)
    meta_p = fam_root / BASE_META_NAME
    gz_p = fam_root / BASE_GZ_NAME
    if meta_p.is_file() and gz_p.is_file():
        return json.loads(meta_p.read_text())

    fam_root.mkdir(parents=True, exist_ok=True)
    lock_p = fam_root / BASE_LOCK_NAME
    with lock_p.open('a+') as lf:
        fcntl.flock(lf.fileno(), fcntl.LOCK_EX)
        if meta_p.is_file() and gz_p.is_file():
            return json.loads(meta_p.read_text())
        # Prefer units/0/primary.tsv if already present on disk so base == unit 0
        u0_p = fam_root / 'units' / '0' / 'primary.tsv'
        raw = u0_p.read_bytes() if u0_p.is_file() else seed_bytes
        raw_sha = _sha256(raw)
        lines_n = len(raw.splitlines(keepends=True))
        comp = gzip.compress(raw, compresslevel=6, mtime=0)
        _atomic_write_bytes(gz_p, comp)
        meta = {
            'schema': SCHEMA_VERSION,
            'sha256': raw_sha,
            'bytes': len(raw),
            'compressed_bytes': len(comp),
            'lines': lines_n,
        }
        _atomic_write_bytes(meta_p, (json.dumps(meta, sort_keys=True) + '\n').encode())
        return meta


@lru_cache(maxsize=3)
def _load_base_cached(fam_root_str: str, expected_sha256: str) -> Tuple[Tuple[bytes, ...], Dict[bytes, int]]:
    fam_root = Path(fam_root_str)
    raw = gzip.decompress((fam_root / BASE_GZ_NAME).read_bytes())
    act_sha = _sha256(raw)
    if act_sha != expected_sha256:
        raise ValueError(f'Corrupt shared_id_base.gz in {fam_root}: {act_sha} != {expected_sha256}')
    lines = tuple(raw.splitlines(keepends=True))
    # First-occurrence index map (buildhog primary tables have unique NIDs; general lines also supported)
    line_to_idx: Dict[bytes, int] = {}
    for i, ln in enumerate(lines):
        if ln not in line_to_idx:
            line_to_idx[ln] = i
    return lines, line_to_idx


def _encode_ops(target_bytes: bytes, line_to_idx: Dict[bytes, int]) -> Tuple[list, List[List[str]]]:
    """Encode arbitrary `target_bytes` as RLE `[start, count]` runs + `['+', literal_line]` ops.

    Preserves 100% exact line order and line terminators for ANY input (sorted, unsorted,
    permuted, subset, superset, or empty). Also returns deduplicated `[nid, line_no_nl]`
    pairs for lines absent from `line_to_idx` to accelerate `merge_database_ids`.
    """
    ops: list = []
    added_pairs: List[List[str]] = []
    seen_added = set()
    cur_start = -1
    cur_len = 0

    for ln in target_bytes.splitlines(keepends=True):
        idx = line_to_idx.get(ln)
        if idx is not None:
            if cur_len > 0 and idx == cur_start + cur_len:
                cur_len += 1
            else:
                if cur_len > 0:
                    ops.append([cur_start, cur_len])
                cur_start = idx
                cur_len = 1
        else:
            if cur_len > 0:
                ops.append([cur_start, cur_len])
                cur_start = -1
                cur_len = 0
            s = ln.decode('utf-8')
            if ops and isinstance(ops[-1], list) and ops[-1][0] == '+':
                ops[-1][1] += s
            else:
                ops.append(['+', s])
            stripped = s.rstrip('\n')
            if stripped:
                nid = stripped.partition('\t')[0]
                if nid not in seen_added:
                    seen_added.add(nid)
                    added_pairs.append([nid, stripped])
    if cur_len > 0:
        ops.append([cur_start, cur_len])
    return ops, added_pairs


def _decode_ops(ops: Sequence, base_lines: Tuple[bytes, ...]) -> bytes:
    chunks: List[bytes] = []
    for op in ops:
        if op[0] == '+':
            chunks.append(op[1].encode('utf-8'))
        else:
            start, count = int(op[0]), int(op[1])
            chunks.append(b''.join(base_lines[start:start + count]))
    return b''.join(chunks)


def encode_unit_delta_bytes(
    fam_root: Path,
    primary_bytes: bytes,
    dbseq_bytes: bytes,
) -> Tuple[bytes, dict]:
    """Encode `(primary_bytes, dbseq_bytes)` against `<fam_root>/shared_id_base.gz` and verify 100% SHA256 roundtrip."""
    meta = ensure_family_base(fam_root, primary_bytes)
    base_sha = meta['sha256']
    base_lines, line_to_idx = _load_base_cached(str(Path(fam_root).resolve()), base_sha)

    prim_sha = _sha256(primary_bytes)
    dbseq_sha = _sha256(dbseq_bytes)
    prim_ops, added_prim = _encode_ops(primary_bytes, line_to_idx)

    same = (primary_bytes == dbseq_bytes)
    payload: dict = {
        'schema': SCHEMA_VERSION,
        'base_sha256': base_sha,
        'primary_sha256': prim_sha,
        'primary_bytes': len(primary_bytes),
        'primary_ops': prim_ops,
        'added_primary_lines': added_prim,
        'dbseq_same_as_primary': same,
        'dbseq_sha256': dbseq_sha,
        'dbseq_bytes': len(dbseq_bytes),
    }

    if same:
        payload['added_extra_lines'] = []
    elif dbseq_bytes.startswith(primary_bytes):
        tail_bytes = dbseq_bytes[len(primary_bytes):]
        tail_str = tail_bytes.decode('utf-8')
        payload['dbseq_tail'] = tail_str
        extra_pairs: List[List[str]] = []
        seen_ex = set()
        for raw_ln in tail_bytes.splitlines(keepends=True):
            if raw_ln in line_to_idx:
                continue
            st = raw_ln.decode('utf-8').rstrip('\n')
            if st:
                nid = st.partition('\t')[0]
                if nid not in seen_ex:
                    seen_ex.add(nid)
                    extra_pairs.append([nid, st])
        payload['added_extra_lines'] = extra_pairs
    else:
        db_ops, added_db = _encode_ops(dbseq_bytes, line_to_idx)
        payload['dbseq_ops'] = db_ops
        prim_nids = {ln.partition(b'\t')[0].decode('utf-8') for ln in primary_bytes.splitlines() if ln.strip()}
        payload['added_extra_lines'] = [pair for pair in added_db if pair[0] not in prim_nids]

    # Mandatory in-memory SHA256 roundtrip proof before committing!
    rec_prim, rec_dbseq = reconstruct_from_payload(fam_root, payload)
    if rec_prim != primary_bytes or _sha256(rec_prim) != prim_sha:
        raise RuntimeError('Lossless primary.tsv roundtrip verification FAILED')
    if rec_dbseq != dbseq_bytes or _sha256(rec_dbseq) != dbseq_sha:
        raise RuntimeError('Lossless Database_sequences_id.txt roundtrip verification FAILED')

    comp_delta = zlib.compress(json.dumps(payload, separators=(',', ':')).encode('utf-8'), level=6)
    return comp_delta, payload


def load_unit_delta_payload(unit_dir: Path) -> dict:
    raw = (Path(unit_dir) / UNIT_DELTA_NAME).read_bytes()
    return json.loads(zlib.decompress(raw).decode('utf-8'))


def reconstruct_from_payload(fam_root: Path, payload: dict) -> Tuple[bytes, bytes]:
    if payload.get('schema') != SCHEMA_VERSION:
        raise ValueError(f"Unsupported unit delta schema: {payload.get('schema')}")
    base_lines, _ = _load_base_cached(str(Path(fam_root).resolve()), payload['base_sha256'])
    rec_prim = _decode_ops(payload['primary_ops'], base_lines)
    if len(rec_prim) != payload['primary_bytes'] or _sha256(rec_prim) != payload['primary_sha256']:
        raise ValueError('Reconstructed primary.tsv SHA256 mismatch')
    if payload.get('dbseq_same_as_primary'):
        rec_db = rec_prim
    elif 'dbseq_tail' in payload:
        rec_db = rec_prim + payload['dbseq_tail'].encode('utf-8')
    else:
        rec_db = _decode_ops(payload['dbseq_ops'], base_lines)
    if len(rec_db) != payload['dbseq_bytes'] or _sha256(rec_db) != payload['dbseq_sha256']:
        raise ValueError('Reconstructed Database_sequences_id.txt SHA256 mismatch')
    return rec_prim, rec_db


def publish_unit_id_tables(fam_root: Path, work_unit_dir: Path, primary_path: Path, dbseq_path: Path) -> dict:
    """Write verified `id_tables.delta.gz` into `work_unit_dir` and remove plaintext duplicates."""
    prim_bytes = Path(primary_path).read_bytes() if Path(primary_path).is_file() else b''
    db_bytes = Path(dbseq_path).read_bytes() if Path(dbseq_path).is_file() else prim_bytes
    comp_delta, payload = encode_unit_delta_bytes(Path(fam_root), prim_bytes, db_bytes)
    delta_dst = Path(work_unit_dir) / UNIT_DELTA_NAME
    _atomic_write_bytes(delta_dst, comp_delta)
    for p in (Path(work_unit_dir) / 'primary.tsv', Path(work_unit_dir) / 'Database_sequences_id.txt'):
        if p.exists() or p.is_symlink():
            p.unlink()
    return {
        'delta_bytes': len(comp_delta),
        'primary_bytes': len(prim_bytes),
        'dbseq_bytes': len(db_bytes),
        'primary_sha256': payload['primary_sha256'],
        'dbseq_sha256': payload['dbseq_sha256'],
    }


def has_unit_delta(scope_dir: Path) -> bool:
    return (Path(scope_dir) / UNIT_DELTA_NAME).is_file()


def read_scope_table_bytes(scope_dir: Path, filename: str) -> Optional[bytes]:
    """Transparently read `primary.tsv` or `Database_sequences_id.txt` from plaintext or lossless delta."""
    scope = Path(scope_dir)
    plain = scope / filename
    if plain.is_file():
        return plain.read_bytes()
    if filename in ('primary.tsv', 'Database_sequences_id.txt') and (scope / UNIT_DELTA_NAME).is_file():
        fam_root = scope.parent.parent
        payload = load_unit_delta_payload(scope)
        rec_prim, rec_db = reconstruct_from_payload(fam_root, payload)
        return rec_prim if filename == 'primary.tsv' else rec_db
    return None


def iter_scope_id_entries_fast(
    scope_dir: Path,
    filename: str,
    emitted_fam_bases: Dict[str, set],
    skip_nids: Optional[set] = None,
) -> List[Tuple[str, str]]:
    """Fast O(delta) reader for Step 2 `merge_database_ids`.

    - Plaintext scopes: read line-by-line identically to legacy behavior.
    - Delta-encoded unit scopes:
      * For `primary.tsv`: the first unit of `<fam_root>` emits its exact reconstructed
        `primary.tsv` and records the tiny set `unemitted_indices` of `shared_id_base.gz`
        lines not present in unit 0. Subsequent units in `<fam_root>` skip all already-emitted
        base indices in O(len(primary_ops)) integer checks and emit ONLY any newly covered
        `unemitted_indices` plus `added_primary_lines` (~0-3 KB instead of 349 MB!).
      * For `Database_sequences_id.txt`: since all `primary.tsv` NIDs of this unit are
        already in `skip_nids` (`primary`), only `added_extra_lines` (plus any base lines in
        `dbseq_ops` not in `skip_nids`) ever need checking!
    """
    scope = Path(scope_dir)
    plain = scope / filename
    if plain.is_file():
        if filename == 'Database_sequences_id.txt' and skip_nids is not None:
            prim_plain = scope / 'primary.tsv'
            if prim_plain.is_file():
                try:
                    st_db = plain.stat()
                    st_pr = prim_plain.stat()
                    if st_db.st_dev == st_pr.st_dev and st_db.st_ino == st_pr.st_ino:
                        return []
                except OSError:
                    pass
        seen = set()
        kept: List[Tuple[str, str]] = []
        with plain.open() as src:
            for raw in src:
                line = raw.rstrip('\n')
                if not line.strip():
                    continue
                nid = line.partition('\t')[0]
                if skip_nids is not None and nid in skip_nids:
                    continue
                if nid not in seen:
                    seen.add(nid)
                    kept.append((nid, line))
        return kept

    delta_p = scope / UNIT_DELTA_NAME
    if not delta_p.is_file():
        return []

    fam_root = scope.parent.parent.resolve()
    fam_key = str(fam_root)
    payload = load_unit_delta_payload(scope)
    return delta_entries(scope, filename, emitted_fam_bases, skip_nids, fam_root, fam_key, payload)


def delta_entries(scope, filename, emitted_fam_bases, skip_nids, fam_root, fam_key, payload):
    """Use one decoded payload for both passes over this scope."""
    if filename == 'primary.tsv':
        if fam_key not in emitted_fam_bases:
            base_lines, _ = _load_base_cached(fam_key, payload['base_sha256'])
            covered = set()
            for op in payload['primary_ops']:
                if op[0] != '+':
                    s, c = int(op[0]), int(op[1])
                    covered.update(range(s, s + c))
            unemitted = frozenset(set(range(len(base_lines))) - covered)
            emitted_fam_bases[fam_key] = unemitted
            rec_prim = _decode_ops(payload['primary_ops'], base_lines)
            if _sha256(rec_prim) != payload['primary_sha256']:
                raise ValueError('Primary SHA256 mismatch in ' + str(scope))
            seen = set()
            kept = []
            for raw_ln in rec_prim.decode('utf-8').splitlines():
                if not raw_ln.strip():
                    continue
                nid = raw_ln.partition('\t')[0]
                if skip_nids is not None and nid in skip_nids:
                    continue
                if nid not in seen:
                    seen.add(nid)
                    kept.append((nid, raw_ln))
            return kept

        unemitted = emitted_fam_bases[fam_key]
        if not unemitted and not payload.get('added_primary_lines'):
            return []
        kept = []
        seen = set()
        if unemitted:
            base_lines, _ = _load_base_cached(fam_key, payload['base_sha256'])
            for op in payload['primary_ops']:
                if op[0] == '+':
                    for raw_ln in op[1].splitlines():
                        if not raw_ln.strip():
                            continue
                        nid = raw_ln.partition('\t')[0]
                        if (skip_nids is None or nid not in skip_nids) and nid not in seen:
                            seen.add(nid)
                            kept.append((nid, raw_ln))
                else:
                    s, c = int(op[0]), int(op[1])
                    hits = sorted(idx for idx in unemitted if s <= idx < s + c)
                    for idx in hits:
                        raw_ln = base_lines[idx].decode('utf-8').rstrip('\n')
                        if not raw_ln.strip():
                            continue
                        nid = raw_ln.partition('\t')[0]
                        if (skip_nids is None or nid not in skip_nids) and nid not in seen:
                            seen.add(nid)
                            kept.append((nid, raw_ln))
            return kept

        for nid, raw_ln in payload.get('added_primary_lines', ()):
            if (skip_nids is None or nid not in skip_nids) and nid not in seen:
                seen.add(nid)
                kept.append((nid, raw_ln))
        return kept

    # filename == 'Database_sequences_id.txt'
    if payload.get('dbseq_same_as_primary'):
        return []
    kept = []
    seen = set()
    if 'dbseq_tail' in payload:
        for raw_ln in payload['dbseq_tail'].splitlines():
            if not raw_ln.strip():
                continue
            nid = raw_ln.partition('\t')[0]
            if (skip_nids is None or nid not in skip_nids) and nid not in seen:
                seen.add(nid)
                kept.append((nid, raw_ln))
        return kept
    base_lines, _ = _load_base_cached(fam_key, payload['base_sha256'])
    _, rec_db = reconstruct_from_payload(fam_root, payload)
    for raw_ln in rec_db.decode('utf-8').splitlines():
        if not raw_ln.strip():
            continue
        nid = raw_ln.partition('\t')[0]
        if (skip_nids is None or nid not in skip_nids) and nid not in seen:
            seen.add(nid)
            kept.append((nid, raw_ln))
    return kept
