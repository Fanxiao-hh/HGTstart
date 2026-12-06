#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
compare_prefilter_vs_tree — 预筛(blast/diamond) vs 建树(inferHGT) 结果对比

输入:
  -f <HGT_final_info.txt.prefilter.txt>   (merge 后的最终表, 含 Pre_* 与 AI(CHE)/hU(CHS) 列)
  -p <HGT_prefilter_results.txt>          (可选: 预筛明细, 含候选列)
输出:
  基因数、预筛候选数、树判定 HGT 数、重叠/召回/精度,
  数值相关性 (Pearson, 纯标准库), Top-K 一致性, 按 Role 分组的指标统计
"""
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
    ap.add_argument("-f", "--final", required=True, help="merge 后的 HGT_final_info.txt.prefilter.txt")
    ap.add_argument("-p", "--prefilter", default="", help="可选: HGT_prefilter_results.txt")
    args = ap.parse_args(argv)
    if not os.path.isfile(args.final):
        print(f"ERROR: {args.final} not found", file=sys.stderr)
        return 1
    header, rows = parse_final(args.final)
    print(f"== 总基因数: {len(rows)} ==")
    has_pre = any(r.get("Pre_hU") not in ("", None, "NA") for r in rows)
    if not has_pre:
        print("WARN: 表中没有 Pre_hU 标注 (prefilter 未运行或 merge 未执行)", file=sys.stderr)

    # 树判定 HGT: Role 列 (HGTstart 口径)
    role_col = next((c for c in ("Role", "role") if c in header), None)
    tree_hgt = {r[next((c for c in header if c == "#GeneName" or c == "GeneName"), "")]: r
                for r in rows if role_col and r.get(role_col, "").upper() == "HGT"}
    print(f"树判定 HGT 基因数: {len(tree_hgt)}")

    # 预筛候选: Pre_BBSUMCAT=OUTGROUP 且 Pre_hU/AI/CHS 过阈
    pref_cand = set()
    for r in rows:
        g = r.get("#GeneName") or r.get("GeneName") or ""
        hu, ai, chs = num(r.get("Pre_hU")), num(r.get("Pre_AI")), num(r.get("Pre_CHS"))
        if hu is None:
            continue
        if (r.get("Pre_BBSUMCAT") == "OUTGROUP" and hu >= 30 and ai is not None
                and ai >= 10 and chs is not None and chs >= 90):
            pref_cand.add(g)
    print(f"预筛候选 (hU>=30 & AI>=10 & CHS>=90 & OUTGROUP): {len(pref_cand)}")
    if tree_hgt and pref_cand:
        overlap = pref_cand & set(tree_hgt)
        rec = len(overlap) / len(tree_hgt)
        prec = len(overlap) / len(pref_cand)
        print(f"重叠: {len(overlap)} | 召回(对树HGT): {rec:.1%} | 精度: {prec:.1%}")

    # 数值相关性: Pre_hU vs hU(CHS), Pre_AI vs AI(CHE)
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
                  else f"{pre_col} vs {tree_col}: n={len(xs)}, 无方差")

    # 按 Role 分组的预筛指标均值
    if role_col:
        print("\n== 按 Role 分组的预筛指标均值 ==")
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
