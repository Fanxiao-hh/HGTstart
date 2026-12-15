"""Bounded, ordered reduction of Step 1 identifier tables."""
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
from pathlib import Path
import time

import family_id_store as store

PRIMARY = 'primary.tsv'
EXTRA = 'Database_sequences_id.txt'
MAX_PREFETCH = 1024 * 1024


def _stat(path):
    try:
        return path.stat()
    except FileNotFoundError:
        return None


def _prefetch(scope):
    root = Path(scope)
    p, q = root / PRIMARY, root / EXTRA
    ps, qs = _stat(p), _stat(q)
    same = ps and qs and (ps.st_dev, ps.st_ino) == (qs.st_dev, qs.st_ino)
    def source(path, meta):
        if meta is None:
            return None
        return path.read_bytes() if meta.st_size <= MAX_PREFETCH else path
    payload = None
    if ps is None or qs is None:
        path = root / store.UNIT_DELTA_NAME
        meta = _stat(path)
        payload = source(path, meta)
    return root, source(p, ps), b'' if same else source(q, qs), payload


def _ordered(scopes, workers):
    if workers == 1:
        yield from map(_prefetch, scopes)
        return
    todo = iter(scopes)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        queue = deque()
        for _ in range(2 * workers):
            item = next(todo, None)
            if item is None:
                break
            queue.append(pool.submit(_prefetch, item))
        while queue:
            ready = queue.popleft().result()
            item = next(todo, None)
            if item is not None:
                queue.append(pool.submit(_prefetch, item))
            yield ready


def _plain(src):
    if not src:
        return
    f = io.TextIOWrapper(io.BytesIO(src), encoding='utf-8') if isinstance(src, bytes) else src.open(encoding='utf-8')
    with f:
        for raw in f:
            line = raw.rstrip('\n')
            if line.strip():
                yield line.partition('\t')[0], line


def _base(root, payload):
    """Exact full-base run. Stream and verify before the caller publishes."""
    digest = hashlib.sha256()
    count = 0
    with gzip.open(root / store.BASE_GZ_NAME, 'rb') as f:
        for raw in f:
            digest.update(raw)
            count += 1
            for text in raw.decode('utf-8').splitlines():
                if text.strip():
                    yield text.partition('\t')[0], text
    if digest.hexdigest() != payload['base_sha256'] or count != payload['primary_ops'][0][1]:
        raise ValueError('Shared base digest or line count mismatch: ' + str(root))


def reduce_ids(scopes, out, workers):
    """The first primary wins. A later primary overrides an earlier fallback."""
    primary, extras, emitted = set(), {}, {}
    keys = {}
    start = last = time.monotonic()
    for index, (scope, p, q, encoded) in enumerate(_ordered(scopes, workers), 1):
        payload = None
        if encoded is not None:
            import json
            import zlib
            raw = encoded if isinstance(encoded, bytes) else encoded.read_bytes()
            payload = json.loads(zlib.decompress(raw))
            if payload.get('schema') != store.SCHEMA_VERSION:
                raise ValueError('Unknown ID table schema in ' + str(scope))
            family = scope.parent.parent
            if family not in keys:
                keys[family] = (str(family.resolve()), payload['base_sha256'])
            key, sha = keys[family]
            if sha != payload['base_sha256']:
                raise ValueError('Inconsistent shared base in ' + str(scope))

        def rows(src, name):
            if src is not None:
                yield from _plain(src)
            elif payload is not None:
                if name == PRIMARY and key not in emitted:
                    ops = payload['primary_ops']
                    if (payload['primary_sha256'] == sha and len(ops) == 1
                            and ops[0][0] == 0 and ops[0][1] > 0):
                        yield from _base(Path(key), payload)
                        emitted[key] = frozenset()
                        return
                yield from store.delta_entries(scope, name, emitted,
                                               primary if name == EXTRA else None,
                                               Path(key), key, payload)

        for nid, line in rows(p, PRIMARY):
            if nid not in primary:
                primary.add(nid)
                out.write(line + '\n')
        for nid, line in rows(q, EXTRA):
            if nid not in primary:
                extras.setdefault(nid, line)
        now = time.monotonic()
        if now - last >= 60 or index == len(scopes):
            print('[step2] ID merge %d/%d scopes, %d primary IDs, %.1f s'
                  % (index, len(scopes), len(primary), now - start), flush=True)
            last = now
    for nid in sorted(extras):
        if nid not in primary:
            out.write(extras[nid] + '\n')
