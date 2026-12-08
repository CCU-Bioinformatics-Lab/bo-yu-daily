#!/usr/bin/env python3
"""Truncal (clonal) SNV fraction vs tree-shape class, within cancer type, TRACERx421 + TCGA (Raynaud 2018).

Re-analysis. Rules fixed before looking at results:
  Tree score (Raynaud 2018 definition) = 1 - mean_leaf_depth / (N - 1); N = clones incl. the clonal (root) clone.
    linear tree -> 0; star (all subclones hang off the root) -> 1 - 1/(N - 1).
  r = Tree score / star maximum for that N (0 = linear, 1 = star).
  Shape class: linear r < 0.25; mixed 0.25 <= r <= 0.75; star r > 0.75.
    N = 3 has only two real shapes (linear r = 0, branched r = 1); for TCGA (weighted mean over top
    50 PhyloWGS trees) "mixed" at N = 3 means the top trees disagree.
  TRACERx: N = nodes in the default tree (tree_edges.tsv); Tree score computed from the edges;
    truncal = 1 - perc_subclonal; groups LUAD, LUSC (Other: n too small, pooled only).
  TCGA: N = round(number of clones), keep |N - round| < 0.25; Tree score as published;
    truncal = clonal / (clonal + subclonal), clonal + subclonal >= 20; tumour types n >= 30 (N >= 3).
  Keep N >= 3 (N <= 2 is always linear).
  N strata: TRACERx 3, 4, 5, 6-7, 8-10, 11-15, 16+; TCGA 3, 4, 5, 6+.
  A. class counts by within-type truncal tertile (all N >= 3) and at N = 3 only.
  B. within type x N stratum: median truncal per class; stratified test linear vs non-linear:
     statistic = weighted mean over strata of [mean within-stratum rank(truncal)/(n+1) of non-linear
     minus linear], weight n_lin*n_non/n; labels permuted within strata, 2,000 times, seed 1.
  C. same as B for star vs non-star.

Usage: python3 -I tools/truncal_vs_treeshape.py <tracerx_dir> <tcga_S1.tsv> <out_dir>
"""
import csv
import random
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

N_PERM = 2000


def fnum(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return v if v == v else None


def ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def star_max(n):
    return 1 - 1 / (n - 1)


def shape_class(r):
    return "linear" if r < 0.25 else ("star" if r > 0.75 else "mixed")


def tree_score_edges(edges):
    nodes = {x for e in edges for x in e}
    kids = defaultdict(list)
    for p, c in edges:
        kids[p].append(c)
    roots = list(nodes - {c for _, c in edges})
    if len(roots) != 1:
        return None, None
    depth = {roots[0]: 0}
    stack = [roots[0]]
    while stack:
        u = stack.pop()
        for v in kids[u]:
            depth[v] = depth[u] + 1
            stack.append(v)
    leaves = [u for u in nodes if not kids[u]]
    n = len(nodes)
    if n < 2:
        return n, 0.0
    return n, 1 - statistics.fmean(depth[l] for l in leaves) / (n - 1)


def nbin(n, bins):
    for lo, hi, lab in bins:
        if lo <= n <= hi:
            return lab
    return None


TX_BINS = [(3, 3, "3"), (4, 4, "4"), (5, 5, "5"), (6, 7, "6-7"), (8, 10, "8-10"), (11, 15, "11-15"), (16, 10**9, "16+")]
TC_BINS = [(3, 3, "3"), (4, 4, "4"), (5, 5, "5"), (6, 10**9, "6+")]


def load_tracerx(d):
    d = Path(d)
    der = d / "derived_tsv"
    hist = {r["tumour_id"]: r["histology_3"] for r in csv.DictReader(open(der / "tumour_histology.tsv"), delimiter="\t")}
    E = defaultdict(list)
    for r in csv.DictReader(open(der / "tree_edges.tsv"), delimiter="\t"):
        E[r["tumour_id"]].append((r["parent"], r["child"]))
    rows = []
    met = d / "extracted/figurecode/data/20221110_TRACERx421_evolutionary_metrics.tsv"
    for r in csv.DictReader(open(met), delimiter="\t"):
        t = r["tumour_id"]
        ps = fnum(r["perc_subclonal"])
        if ps is None or t not in E:
            continue
        n, ts = tree_score_edges(E[t])
        if n is None or n < 3:
            continue
        rr = ts / star_max(n)
        rows.append({"id": t, "type": hist.get(t, "NA"), "n": n, "nbin": nbin(n, TX_BINS), "ts": ts, "r": rr,
                     "cls": shape_class(rr), "truncal": 1 - ps})
    return rows


def load_tcga(path):
    rows = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        c, s, k, ts = (fnum(r[x]) for x in ("number of clonal mutations", "number of subclonal mutations",
                                             "number of clones", "Tree score"))
        if None in (c, s, k, ts) or c + s < 20:
            continue
        n = round(k)
        if abs(k - n) >= 0.25 or n < 3:
            continue
        rr = ts / star_max(n)
        rows.append({"id": r["sample_name"], "type": r["tumor type"], "n": n, "nbin": nbin(n, TC_BINS), "ts": ts,
                     "r": rr, "cls": shape_class(rr), "truncal": c / (c + s)})
    return rows


def tertiles(xs):
    s = sorted(xs)
    return s[len(s) // 3], s[2 * len(s) // 3]


def strat_test(rows, grp_fn, seed=1):
    """Stratified rank-difference test; rows already restricted to one type; strata = nbin."""
    strata = defaultdict(list)
    for r in rows:
        strata[r["nbin"]].append(r)
    blocks = []
    for xs in strata.values():
        g = [grp_fn(r) for r in xs]
        if sum(g) == 0 or sum(g) == len(g):
            continue
        rk = ranks([r["truncal"] for r in xs])
        blocks.append(([x / (len(xs) + 1) for x in rk], g))

    def stat(bl):
        num = den = 0.0
        for rk, g in bl:
            a = [x for x, gi in zip(rk, g) if gi]
            b = [x for x, gi in zip(rk, g) if not gi]
            w = len(a) * len(b) / len(rk)
            num += w * (statistics.fmean(a) - statistics.fmean(b))
            den += w
        return num / den if den else float("nan")

    if not blocks:
        return float("nan"), float("nan"), 0
    obs = stat(blocks)
    rng = random.Random(seed)
    hits = 0
    for _ in range(N_PERM):
        pb = []
        for rk, g in blocks:
            g2 = g[:]
            rng.shuffle(g2)
            pb.append((rk, g2))
        if abs(stat(pb)) >= abs(obs) - 1e-12:
            hits += 1
    return obs, (hits + 1) / (N_PERM + 1), sum(len(rk) for rk, _ in blocks)


def write(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([f"{x:.3f}" if isinstance(x, float) else x for x in r])


def med(xs):
    return statistics.median(xs) if xs else "NA"


def analyse(ds, rows, types, bins, out_A, out_B, out_T):
    CLS = ["linear", "mixed", "star"]
    for t in types:
        sub = rows if t == "ALL" else [r for r in rows if r["type"] == t]
        if not sub:
            continue
        # A: tertiles within type
        lo, hi = tertiles([r["truncal"] for r in sub])
        for lab, f in (("T1_low", lambda x: x < lo), ("T2_mid", lambda x: lo <= x < hi), ("T3_high", lambda x: x >= hi)):
            xs = [r for r in sub if f(r["truncal"])]
            c = Counter(r["cls"] for r in xs)
            rng = f"{min(r['truncal'] for r in xs):.2f}-{max(r['truncal'] for r in xs):.2f}" if xs else "NA"
            out_A.append([ds, t, "N>=3", lab, rng, len(xs)] + [c[k] for k in CLS] +
                         [round(c["linear"] / len(xs), 3) if xs else "NA"])
        n3 = [r for r in sub if r["n"] == 3]
        if len(n3) >= 15:
            lo3, hi3 = tertiles([r["truncal"] for r in n3])
            for lab, f in (("T1_low", lambda x: x < lo3), ("T2_mid", lambda x: lo3 <= x < hi3), ("T3_high", lambda x: x >= hi3)):
                xs = [r for r in n3 if f(r["truncal"])]
                c = Counter(r["cls"] for r in xs)
                rng = f"{min(r['truncal'] for r in xs):.2f}-{max(r['truncal'] for r in xs):.2f}" if xs else "NA"
                out_A.append([ds, t, "N=3", lab, rng, len(xs)] + [c[k] for k in CLS] +
                             [round(c["linear"] / len(xs), 3) if xs else "NA"])
        # B: per stratum medians
        for _, _, nb in bins:
            xs = [r for r in sub if r["nbin"] == nb]
            if not xs:
                continue
            out_B.append([ds, t, nb, len(xs)] + sum(([sum(r["cls"] == k for r in xs), med([r["truncal"] for r in xs if r["cls"] == k])] for k in CLS), []))
        if t != "ALL":
            d1, p1, n1 = strat_test(sub, lambda r: r["cls"] != "linear")
            d2, p2, n2 = strat_test(sub, lambda r: r["cls"] == "star")
            out_T.append([ds, t, len(sub), n1, d1, p1, n2, d2, p2])
    # pooled across types: strata = type x nbin
    pooled = [dict(r, nbin=f"{r['type']}|{r['nbin']}") for r in rows if r["type"] in types]
    d1, p1, n1 = strat_test(pooled, lambda r: r["cls"] != "linear")
    d2, p2, n2 = strat_test(pooled, lambda r: r["cls"] == "star")
    out_T.append([ds, "POOLED(type x N)", len(pooled), n1, d1, p1, n2, d2, p2])


def main():
    txdir, tcga, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    tx = load_tracerx(txdir)
    tc = load_tcga(tcga)
    write(out / "per_tumour_tracerx.tsv", ["id", "type", "N", "tree_score", "r", "class", "truncal"],
          [[r["id"], r["type"], r["n"], r["ts"], r["r"], r["cls"], r["truncal"]] for r in tx])
    write(out / "per_sample_tcga.tsv", ["id", "type", "N", "tree_score", "r", "class", "truncal"],
          [[r["id"], r["type"], r["n"], r["ts"], r["r"], r["cls"], r["truncal"]] for r in tc])
    A, B, T = [], [], []
    analyse("TRACERx", tx, ["LUAD", "LUSC", "ALL"], TX_BINS, A, B, T)
    tc_types = sorted(t for t, k in Counter(r["type"] for r in tc).items() if k >= 30)
    analyse("TCGA", tc, tc_types + ["ALL"], TC_BINS, A, B, T)
    write(out / "class_by_truncal_tertile.tsv",
          ["dataset", "type", "N_set", "truncal_tertile", "truncal_range", "n", "linear", "mixed", "star", "frac_linear"], A)
    write(out / "truncal_by_class_stratum.tsv",
          ["dataset", "type", "N_stratum", "n", "n_linear", "med_linear", "n_mixed", "med_mixed", "n_star", "med_star"], B)
    write(out / "stratified_tests.tsv",
          ["dataset", "type", "n", "n_used_nonlinear", "diff_nonlinear_minus_linear", "p_nonlinear",
           "n_used_star", "diff_star_minus_nonstar", "p_star"], T)


if __name__ == "__main__":
    main()
