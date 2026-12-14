#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compare prefilter scores and tree-based calls in HGT_final_info.txt.prefilter.txt. Optionally read the complete HGT_prefilter_results.txt table."""
import argparse
import math
import os
import sys


def parse_final(path):
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        header = None
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            f = line.split("\t")
            if header is None:
                header = f
                continue
            rows.append(dict(zip(header, f)))
    return header, rows


def num(x):
    if x in ("", ".", "NA", "N/A"):
        return None
    try:
        return float(str(x).split("(")[0])
    except ValueError:
        return None


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    if sxx <= 0 or syy <= 0:
        return None
    return sxy / math.sqrt(sxx * syy)


def main(argv=None):
    ap = argparse.ArgumentParser(description="prefilter vs tree-based HGT comparison")
    ap.add_argument("-f", "--final", required=True, help="HGT_final_info.txt.prefilter.txt after merging")
    ap.add_argument("-p", "--prefilter", default="", help="Optional HGT_prefilter_results.txt")
    args = ap.parse_args(argv)
    if not os.path.isfile(args.final):
        print(f"ERROR: {args.final} not found", file=sys.stderr)
        return 1
    header, rows = parse_final(args.final)
    print(f"Total genes: {len(rows)}")
    has_pre = any(r.get("Pre_hU") not in ("", None, "NA") for r in rows)
    if not has_pre:
        print("WARN: Pre_hU is absent. Check the prefilter and merge steps.", file=sys.stderr)

    # Determine tree-based calls from the Role column.
    role_col = next((c for c in ("Role", "role") if c in header), None)
    tree_hgt = {r[next((c for c in header if c == "#GeneName" or c == "GeneName"), "")]: r
                for r in rows if role_col and r.get(role_col, "").upper() == "HGT"}
    print(f"Tree-based HGT calls: {len(tree_hgt)}")

    # Check OUTGROUP membership and the prefilter cutoffs.
    pref_cand = set()
    for r in rows:
        g = r.get("#GeneName") or r.get("GeneName") or ""
        hu, ai, chs = num(r.get("Pre_hU")), num(r.get("Pre_AI")), num(r.get("Pre_CHS"))
        if hu is None:
            continue
        if (r.get("Pre_BBSUMCAT") == "OUTGROUP" and hu >= 30 and ai is not None
                and ai >= 10 and chs is not None and chs >= 90):
            pref_cand.add(g)
    print(f"Prefilter candidates (hU>=30, AI>=10, CHS>=90, OUTGROUP): {len(pref_cand)}")
    if tree_hgt and pref_cand:
        overlap = pref_cand & set(tree_hgt)
        rec = len(overlap) / len(tree_hgt)
        prec = len(overlap) / len(pref_cand)
        print(f"Overlap: {len(overlap)} | Recall relative to tree calls: {rec:.1%} | Precision: {prec:.1%}")

    # Compare Pre_hU and Pre_AI with the corresponding tree metrics.
    for pre_col, tree_col in (("Pre_hU", "hU(CHS)"), ("Pre_AI", "AI(CHE)"),
                              ("Pre_CHS", "CHS"), ("Pre_AIS", "NodeLevel")):
        xs, ys = [], []
        for r in rows:
            a, b = num(r.get(pre_col)), num(r.get(tree_col))
            if a is not None and b is not None:
                xs.append(a)
                ys.append(b)
        if xs:
            p = pearson(xs, ys)
            print(f"Pearson({pre_col}, {tree_col}): n={len(xs)}, r={p:.3f}" if p is not None
                  else f"{pre_col} vs {tree_col}: n={len(xs)}, zero variance")

    # Group mean prefilter scores by role.
    if role_col:
        print("\nMean prefilter metrics by role")
        print(f"{'Role':<10} {'n':>6} {'Pre_hU':>9} {'Pre_AI':>9} {'Pre_CHS':>9} {'Pre_ACC':>9} {'Pre_AIS':>9}")
        by_role = {}
        for r in rows:
            by_role.setdefault(r.get(role_col, "NA"), []).append(r)
        for role, rs in sorted(by_role.items()):
            n = len(rs)
            if n == 0:
                continue
            means = []
            for col in ("Pre_hU", "Pre_AI", "Pre_CHS", "Pre_ACC", "Pre_AIS"):
                vals = [num(x.get(col)) for x in rs]
                vals = [v for v in vals if v is not None]
                means.append(f"{sum(vals) / len(vals):.1f}" if vals else "NA")
            print(f"{role:<10} {n:>6} " + " ".join(f"{m:>9}" for m in means))
    return 0


if __name__ == "__main__":
    sys.exit(main())
