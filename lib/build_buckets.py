#!/usr/bin/env python3
"""hgtstart4: pre-bucket seq/*.pep.gz + *.cds.gz by kingdom--phylum.

pep files are 8-column TSV (nid defn species taxid acc HOG pep annot); the
defn column carries 'kingdom--phylum--genus_species.NID'. cds files are 2-column
TSV (nid cds) and are line-aligned with their same-numbered .pep.gz file (same
NID order, same row count). We bucket BOTH by the pep defn's kingdom--phylum,
so the two stay aligned bucket-for-bucket.

Output layout (under -o):
  sub_<kingdom>--<phylum>.pep.gz   (full 8-column rows, gzip)
  sub_<kingdom>--<phylum>.cds.gz   (2-column rows, gzip)
  subdb_list.txt                   (bucket_name \\t seq_count, one per line)
"""
import argparse
import gzip
import os
import re
import shutil
from multiprocessing import Pool


def parse_lineage(defn):
    """defn -> 'kingdom--phylum'."""
    x = defn
    if '.n_' in x:
        x = x.rsplit('.n_', 1)[0]
    parts = x.split('--')
    kingdom = parts[0] if len(parts) > 0 and parts[0] else 'NA'
    phylum = parts[1] if len(parts) > 1 and parts[1] else 'NA'
    return '%s--%s' % (kingdom, phylum)


def safe_name(key):
    return re.sub(r'[^A-Za-z0-9_.-]+', '_', key)


def _worker(args):
    """Bucket a batch of seq files (pep+cds aligned) into private shards."""
    seq_paths, tmp_dir = args
    os.makedirs(tmp_dir, exist_ok=True)
    pep_w = {}
    cds_w = {}
    safe_of = {}
    # nid2bucket index: nid -> safe bucket name, one line per sequence. Written per
    # worker shard here and merged into out_dir/nid2bucket.tsv.gz by main(), so
    # buildhog can locate each candidate NID's bucket in O(1) instead of scanning
    # every sub_*.pep.gz (28G) to find it.
    nid2bucket_f = open(os.path.join(tmp_dir, 'nid2bucket.tsv'), 'w')
    for pep_path in seq_paths:
        cds_path = pep_path.replace('.pep.gz', '.cds.gz')
        if not os.path.isfile(cds_path):
            continue
        with gzip.open(pep_path, 'rt') as pf, gzip.open(cds_path, 'rt') as cf:
            for pline in pf:
                cline = cf.readline()
                if not cline:
                    break
                pcols = pline.rstrip('\n').split('\t')
                if len(pcols) < 8:
                    continue
                key = parse_lineage(pcols[1])
                safe = safe_of.get(key)
                if safe is None:
                    safe = safe_name(key)
                    safe_of[key] = safe
                    pep_w[key] = gzip.open(os.path.join(tmp_dir, 'sub_%s.pep.gz' % safe), 'wt')
                    cds_w[key] = gzip.open(os.path.join(tmp_dir, 'sub_%s.cds.gz' % safe), 'wt')
                pep_w[key].write(pline)
                cds_w[key].write(cline)
                nid2bucket_f.write('%s\t%s\n' % (pcols[0], safe))
    nid2bucket_f.close()
    for w in list(pep_w.values()) + list(cds_w.values()):
        w.close()
    return sorted(pep_w.keys())


def _merge(args):
    """Concatenate all workers' shards for one bucket (pep and cds)."""
    key, safe, worker_dirs, out_dir = args
    for ext in ('.pep.gz', '.cds.gz'):
        out_path = os.path.join(out_dir, 'sub_%s%s' % (safe, ext))
        with open(out_path, 'wb') as out:
            for wd in worker_dirs:
                part = os.path.join(wd, 'sub_%s%s' % (safe, ext))
                if os.path.isfile(part):
                    with open(part, 'rb') as f:
                        shutil.copyfileobj(f, out)
    return key


def main():
    ap = argparse.ArgumentParser(description='pre-bucket seq (pep+cds) by kingdom--phylum')
    ap.add_argument('-seq', required=True, help='database seq/ directory (*.pep.gz + *.cds.gz)')
    ap.add_argument('-o', required=True, help='output directory')
    ap.add_argument('-th', '--threads', type=int, default=32)
    args = ap.parse_args()

    seq_dir = args.seq.rstrip('/')
    out_dir = args.o.rstrip('/')
    os.makedirs(out_dir, exist_ok=True)
    pep_files = sorted(f for f in os.listdir(seq_dir) if f.endswith('.pep.gz'))
    paths = [os.path.join(seq_dir, fn) for fn in pep_files]
    print('[build_buckets] %d pep files (+ cds), %d threads' % (len(pep_files), args.threads), flush=True)

    nw = min(args.threads, len(paths))
    batches = [[] for _ in range(nw)]
    for i, p in enumerate(paths):
        batches[i % nw].append(p)

    tmp_root = os.path.join(out_dir, '.tmp')
    worker_dirs = [os.path.join(tmp_root, 'w%02d' % i) for i in range(nw)]

    with Pool(nw) as pool:
        key_sets = pool.map(_worker, list(zip(batches, worker_dirs)), chunksize=1)

    keys = set()
    for ks in key_sets:
        keys.update(ks)
    keys = sorted(keys)
    print('[build_buckets] phase1 done: %d kingdom--phylum buckets' % len(keys), flush=True)

    merge_args = [(k, safe_name(k), worker_dirs, out_dir) for k in keys]
    with Pool(nw) as pool:
        pool.map(_merge, merge_args, chunksize=1)

    # Merge per-worker nid2bucket shards -> out_dir/nid2bucket.tsv.gz (nid -> safe bucket),
    # so buildhog can locate a candidate NID's bucket in O(1) instead of scanning 28G.
    with gzip.open(os.path.join(out_dir, 'nid2bucket.tsv.gz'), 'wt') as gz:
        for wd in worker_dirs:
            part = os.path.join(wd, 'nid2bucket.tsv')
            if os.path.isfile(part):
                with open(part) as f:
                    shutil.copyfileobj(f, gz)
    print('[build_buckets] nid2bucket index written', flush=True)

    counts = {}
    for key in keys:
        safe = safe_name(key)
        final = os.path.join(out_dir, 'sub_%s.pep.gz' % safe)
        c = 0
        with gzip.open(final, 'rt') as f:
            for _ in f:
                c += 1
        counts[key] = c
    with open(os.path.join(out_dir, 'subdb_list.txt'), 'w') as o:
        for key in keys:
            o.write('%s\t%d\n' % (key, counts[key]))

    shutil.rmtree(tmp_root, ignore_errors=True)
    total = sum(counts.values())
    print('[build_buckets] done: %d seqs, %d kingdom--phylum buckets' % (total, len(keys)), flush=True)


if __name__ == '__main__':
    main()
