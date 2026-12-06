#!/usr/bin/env python3
"""vog_library — 构建 VOG 全病毒合并库 (单桶)。

从 <db>/subdb/*/vog/*.fasta 拼接全部病毒序列 → <db>/routinedatabase/vog/vog.faa
→ diamond makedb → vog.faa.dmnd。db 级一次性操作 (第一轮 VOG 管线的搜索目标)。

用法: python3 vog_library.py -db <database> [-th N] [-force]
"""
import argparse
import glob
import os
import sys

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE_DIR)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('-db', required=True, help='HGTstart 数据库目录')
    ap.add_argument('-out', default='', help='输出 FASTA (默认 <db>/routinedatabase/vog/vog.faa)')
    ap.add_argument('-force', action='store_true')
    args = ap.parse_args(argv)

    out = args.out or os.path.join(args.db, 'routinedatabase', 'vog', 'vog.faa')
    if os.path.isfile(out) and not args.force:
        print('[vog_library] %s exists (use -force to rebuild)' % out)
        return 0
    os.makedirs(os.path.dirname(out), exist_ok=True)

    files = sorted(glob.glob(os.path.join(args.db, 'subdb', '*', 'vog', '*.fasta')))
    if not files:
        print('[vog_library] no vog/*.fasta under %s/subdb' % args.db, file=sys.stderr)
        return 2
    seen_sha = set()
    n_seq = n_dup = 0
    with open(out, 'w') as o:
        for f in files:
            with open(f) as fh:
                cur_def, cur_seq = None, ''
                for line in fh:
                    line = line.rstrip('\n')
                    if line.startswith('>'):
                        if cur_def:
                            import hashlib
                            key = hashlib.sha256(cur_seq.encode()).hexdigest()
                            if key not in seen_sha:
                                seen_sha.add(key)
                                o.write(cur_def + '\n' + cur_seq + '\n')
                                n_seq += 1
                            else:
                                n_dup += 1
                        cur_def, cur_seq = line, ''
                    elif cur_def is not None:
                        cur_seq += line.strip()
                if cur_def:
                    import hashlib
                    key = hashlib.sha256(cur_seq.encode()).hexdigest()
                    if key not in seen_sha:
                        seen_sha.add(key)
                        o.write(cur_def + '\n' + cur_seq + '\n')
                        n_seq += 1
                    else:
                        n_dup += 1
    print('[vog_library] %d files -> %d unique seqs (%d dups) -> %s'
          % (len(files), n_seq, n_dup, out))

    # makedb
    import importlib.util
    bt_path = os.path.join(BASE_DIR, 'blocks', 'buildtree')
    from importlib.machinery import SourceFileLoader
    try:
        mod = SourceFileLoader('buildtree_mod', bt_path).load_module()
    except SystemExit:
        return 2
    try:
        mod.diamond_makedb(out, out + '.dmnd')
        print('[vog_library] makedb done: %s.dmnd' % out)
        return 0
    except SystemExit:
        print('[vog_library] makedb failed', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
