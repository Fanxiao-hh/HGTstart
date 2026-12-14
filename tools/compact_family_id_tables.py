#!/usr/bin/env python3
"""Lossless, SHA256-verified in-place compactor for existing `.hgtstart6/families` ID tables.

1. Giant orthology-split families (`families/<gid>/units/*`):
   - Seeds `<gid>/shared_id_base.gz` once from `units/0/primary.tsv` (or first completed unit).
   - Converts every completed `units/<i>/{primary.tsv, Database_sequences_id.txt}` into
     `units/<i>/id_tables.delta.gz` ONLY AFTER verifying in-memory roundtrip
     `SHA256(reconstruct) == SHA256(original)` 100%, reclaiming ~99.98% of disk
     (e.g. 4.56 TiB -> ~0.35 GiB on Bacteria 495 case 1..11) without altering a single byte.
2. Regular single-directory families (`families/<gid>/`):
   - If `primary.tsv` and `Database_sequences_id.txt` have distinct inodes (`st_ino`) and
     identical content, atomically hardlinks them (`os.link`) after full byte comparison.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
from typing import Optional, Sequence
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))

import family_id_store as store


def _compact_one_unit(fam_root: Path, unit_dir: Path, dry_run: bool = False) -> dict:
    prim_p = unit_dir / 'primary.tsv'
    db_p = unit_dir / 'Database_sequences_id.txt'
    delta_p = unit_dir / store.UNIT_DELTA_NAME
    if not (unit_dir / 'outputs.json').is_file():
        return {'status': 'skipped_incomplete', 'reclaimed_bytes': 0, 'after_bytes': 0}
    if delta_p.is_file() and not prim_p.exists() and not db_p.exists():
        return {'status': 'already_compacted', 'reclaimed_bytes': 0, 'after_bytes': delta_p.stat().st_size}
    if not prim_p.is_file() and not db_p.is_file():
        return {'status': 'no_tables', 'reclaimed_bytes': 0, 'after_bytes': 0}

    inodes = {}
    prim_bytes = b''
    db_bytes = b''
    if prim_p.is_file():
        st_p = prim_p.stat()
        prim_bytes = prim_p.read_bytes()
        inodes[(st_p.st_dev, st_p.st_ino)] = st_p.st_size
    if db_p.is_file():
        st_d = db_p.stat()
        if prim_p.is_file() and (st_d.st_dev, st_d.st_ino) == (st_p.st_dev, st_p.st_ino):
            db_bytes = prim_bytes
        else:
            db_bytes = db_p.read_bytes()
            inodes[(st_d.st_dev, st_d.st_ino)] = st_d.st_size
    else:
        db_bytes = prim_bytes
    if not prim_p.is_file():
        prim_bytes = db_bytes

    physical_before = sum(inodes.values())
    comp_delta, payload = store.encode_unit_delta_bytes(fam_root, prim_bytes, db_bytes)
    if not dry_run:
        store._atomic_write_bytes(delta_p, comp_delta)
        for p in (prim_p, db_p):
            if p.exists() or p.is_symlink():
                p.unlink()
    return {
        'status': 'migrated',
        'before_bytes': physical_before,
        'after_bytes': len(comp_delta),
        'reclaimed_bytes': max(0, physical_before - len(comp_delta)),
        'primary_sha256': payload['primary_sha256'],
        'dbseq_sha256': payload['dbseq_sha256'],
    }


def _hardlink_regular_family(fam_dir: Path, dry_run: bool = False) -> dict:
    prim_p = fam_dir / 'primary.tsv'
    db_p = fam_dir / 'Database_sequences_id.txt'
    if not (fam_dir / 'outputs.json').is_file() or not prim_p.is_file() or not db_p.is_file():
        return {'status': 'skipped', 'reclaimed_bytes': 0}
    st_p = prim_p.stat()
    st_d = db_p.stat()
    if (st_p.st_dev, st_p.st_ino) == (st_d.st_dev, st_d.st_ino):
        return {'status': 'already_linked', 'reclaimed_bytes': 0}
    if st_p.st_size != st_d.st_size:
        return {'status': 'different_size', 'reclaimed_bytes': 0}
    b_p = prim_p.read_bytes()
    b_d = db_p.read_bytes()
    if b_p != b_d:
        return {'status': 'different_content', 'reclaimed_bytes': 0}
    if not dry_run:
        tmp = prim_p.with_name(f'.primary.tsv.link_{os.getpid()}')
        if tmp.exists():
            tmp.unlink()
        os.link(db_p, tmp)
        os.replace(tmp, prim_p)
    return {'status': 'hardlinked', 'reclaimed_bytes': st_p.st_size}


def compact_workdir(workdir: Path, threads: int = 16, gids: Optional[Sequence[int]] = None,
                    skip_regular: bool = False, dry_run: bool = False) -> dict:
    t0 = time.time()
    fam_base = Path(workdir) / '.hgtstart6' / 'families'
    if not fam_base.is_dir():
        raise FileNotFoundError(f'Missing families directory: {fam_base}')

    unit_families = []
    regular_families = []
    if gids is not None:
        candidates = [fam_base / str(g) for g in gids if (fam_base / str(g)).is_dir()]
    else:
        candidates = sorted((p for p in fam_base.iterdir() if p.is_dir()), key=lambda p: p.name)

    for fd in candidates:
        if (fd / 'units').is_dir():
            unit_families.append(fd)
        elif not skip_regular:
            regular_families.append(fd)

    stats = {
        'workdir': str(workdir),
        'dry_run': dry_run,
        'unit_families_scanned': len(unit_families),
        'units_migrated': 0,
        'units_already_compacted': 0,
        'base_compressed_bytes_total': 0,
        'unit_delta_bytes_total': 0,
        'unit_reclaimed_bytes': 0,
        'regular_families_scanned': len(regular_families),
        'regular_hardlinked': 0,
        'regular_reclaimed_bytes': 0,
    }

    for fam_root in unit_families:
        units_dir = fam_root / 'units'
        unit_dirs = sorted(
            (u for u in units_dir.iterdir() if u.is_dir() and (u / 'outputs.json').is_file()),
            key=lambda p: int(p.name) if p.name.isdigit() else 10**9,
        )
        if not unit_dirs:
            continue
        # Ensure family shared base is created once before launching parallel unit workers
        if not (fam_root / store.BASE_META_NAME).is_file():
            seed_u = next(
                (u for u in unit_dirs if (u / 'primary.tsv').is_file() or (u / 'Database_sequences_id.txt').is_file()),
                None,
            )
            if seed_u is not None and not dry_run:
                seed_file = (seed_u / 'primary.tsv') if (seed_u / 'primary.tsv').is_file() else (seed_u / 'Database_sequences_id.txt')
                meta = store.ensure_family_base(fam_root, seed_file.read_bytes())
                stats['base_compressed_bytes_total'] += meta['compressed_bytes']
        else:
            meta = json.loads((fam_root / store.BASE_META_NAME).read_text())
            stats['base_compressed_bytes_total'] += meta.get('compressed_bytes', 0)

        with ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
            futs = [pool.submit(_compact_one_unit, fam_root, u, dry_run) for u in unit_dirs]
            for fut in as_completed(futs):
                r = fut.result()
                if r['status'] == 'migrated':
                    stats['units_migrated'] += 1
                    stats['unit_reclaimed_bytes'] += r['reclaimed_bytes']
                    stats['unit_delta_bytes_total'] += r['after_bytes']
                elif r['status'] == 'already_compacted':
                    stats['units_already_compacted'] += 1
                    stats['unit_delta_bytes_total'] += r['after_bytes']

    if regular_families:
        with ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
            for r in pool.map(lambda d: _hardlink_regular_family(d, dry_run), regular_families):
                if r['status'] == 'hardlinked':
                    stats['regular_hardlinked'] += 1
                    stats['regular_reclaimed_bytes'] += r['reclaimed_bytes']

    total_reclaimed = stats['unit_reclaimed_bytes'] + stats['regular_reclaimed_bytes']
    stats['total_reclaimed_bytes'] = total_reclaimed
    stats['total_reclaimed_GiB'] = round(total_reclaimed / (1024 ** 3), 3)
    stats['unit_storage_after_GiB'] = round(
        (stats['base_compressed_bytes_total'] + stats['unit_delta_bytes_total']) / (1024 ** 3), 4
    )
    stats['elapsed_seconds'] = round(time.time() - t0, 2)
    return stats


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workdir', required=True, type=Path, help='HGTstart6 workdir containing .hgtstart6/families')
    ap.add_argument('--threads', type=int, default=16)
    ap.add_argument('--gids', default='', help='Optional comma-separated family GIDs (e.g. 9,513)')
    ap.add_argument('--units-only', action='store_true', help='Only compact multi-unit families')
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--receipt', type=Path, default=None, help='Optional JSON receipt output path')
    args = ap.parse_args(argv)

    gid_list = [int(x) for x in args.gids.split(',') if x.strip()] if args.gids else None
    report = compact_workdir(
        args.workdir, threads=args.threads, gids=gid_list,
        skip_regular=args.units_only, dry_run=args.dry_run,
    )
    text = json.dumps(report, indent=2)
    print(text)
    if args.receipt:
        args.receipt.parent.mkdir(parents=True, exist_ok=True)
        args.receipt.write_text(text + '\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
