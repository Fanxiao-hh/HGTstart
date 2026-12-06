"""Immutable EX bucket transactions on a shared filesystem.

Advisory locks avoid duplicate searches, but are not the integrity boundary:
each attempt owns all of its temporary files, and an atomic directory rename
publishes all query hits and their manifest together. A second publisher cannot
replace the first nonempty result directory, even if cluster locks fail.
"""
import errno
import hashlib
import json
import os
from pathlib import Path

SCHEMA = 2
RESULTS = '.bucket_results'


def component(value):
    if not value or value in ('.', '..') or '/' in value or '\\' in value:
        raise ValueError('Invalid EX cache path component: %r' % value)
    return value


def bucket_path(batch_dir, bucket):
    return Path(batch_dir) / RESULTS / component(bucket)


def query_path(batch_dir, bucket, token):
    return bucket_path(batch_dir, bucket) / 'hits' / (component(token) + '.tsv')


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def complete(batch_dir, bucket, query_ids=None, query_token=None, all_hits=False):
    """Verify committed files; consumers also check the SHA of their own hits."""
    try:
        folder = bucket_path(batch_dir, bucket)
        with (folder / 'complete.json').open() as stream:
            marker = json.load(stream)
        if all_hits and marker.get('all_bucket_hits') is not True:
            return False
        sizes, hashes = marker['query_sizes'], marker['query_sha256']
        if (marker['schema'] != SCHEMA or not isinstance(sizes, dict)
                or not sizes or not isinstance(hashes, dict) or set(sizes) != set(hashes)):
            return False
        if query_ids is not None and set(sizes) != set(query_ids):
            return False
        tokens = [query_token] if query_token is not None else sizes
        for token in tokens:
            path = query_path(batch_dir, bucket, token)
            size, sha = sizes[token], hashes[token]
            if (type(size) is not int or size < 0 or not isinstance(sha, str)
                    or len(sha) != 64 or path.stat().st_size != size):
                return False
            if query_token is not None and digest(path) != sha:
                return False
        return True
    except (OSError, ValueError, TypeError, KeyError):
        return False


def publish(attempt, batch_dir, bucket, query_ids, all_hits=False):
    """Commit once, or accept a complete winner; never overwrite published hits."""
    destination = bucket_path(batch_dir, bucket)
    try:
        os.rename(attempt, destination)
        return True
    except OSError as exc:
        if exc.errno not in (errno.EEXIST, errno.ENOTEMPTY):
            raise
        if not complete(batch_dir, bucket, query_ids=query_ids, all_hits=all_hits):
            raise RuntimeError('Damaged committed EX bucket: %s; use a fresh cache '
                               'after all workers have stopped' % destination) from exc
        return False
