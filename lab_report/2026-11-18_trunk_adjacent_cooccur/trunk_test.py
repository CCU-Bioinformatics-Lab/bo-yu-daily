"""Trunk-adjacent clone vs trunk: does the data support two clones? (README §3; rules written before the run)

python3 trunk_test.py /bip8_disk/boyu114/trunk_adj_cooccur_2026-11-18 > summary.txt   (writes per_clone.tsv)
Known truth labels. Split: free CCF for trunk T (0.80-1.00) and clone A (0.50-1.00), T-A pairs as ancestor.
Merged: one CCF (0.50-1.00), pairs as same clone. Pattern probabilities and eps as ../2026-11-16_cooccurrence_oracle.
"""
import collections as co
import csv
import math
import statistics as st
import sys
from pathlib import Path

import numpy as np

ROOT, HERE = Path(sys.argv[1]), Path(__file__).resolve().parent
ERR, EPS, STEP = 1e-3, 0.01, 0.002
GT = np.round(np.arange(0.80, 1.0 + 1e-9, STEP), 6)
GA = np.round(np.arange(0.50, 1.0 + 1e-9, STEP), 6)


def read(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def binom_ll(k, n, grid, t):
    p = np.clip(t * grid, ERR, 1 - ERR)
    return k.sum() * np.log(p) + (n - k).sum() * np.log1p(-p)


def lp(x):
    return np.log((1 - EPS) * np.maximum(x, 0) + EPS / 4)


rows = []
for s in range(101, 401):
    W = ROOT / f"in{s}"
    tt = read(W / "truth_tree.tsv")
    par = {r["clone"]: r["parent"] for r in tt}
    ccf = {r["clone"]: float(r["true_ccf"]) for r in tt}
    T = next(c for c in par if par[c] == "root")
    adj = [c for c in par if par[c] == T and 1 - ccf[c] < 0.1]
    if not adj:
        continue
    truth = {r["mutation_id"]: r["clone"] for r in read(W / "truth.tsv")}
    cnt, t = {}, None
    for r in read(W / "data_hp.tsv"):
        t = float(r["tumour_content"])
        h = "1" if r["snv_hp"] == "HP1" else "2"
        cnt[r["mutation_id"]] = (int(r[f"alt_hp{h}"]), int(r[f"ref_hp{h}"]) + int(r[f"alt_hp{h}"]))
    prs = read(W / "pairs.tsv")
    for A in adj:
        mT = [m for m in truth if truth[m] == T]
        mA = [m for m in truth if truth[m] == A]
        kT, nT = (np.array([cnt[m][i] for m in mT], float) for i in (0, 1))
        kA, nA = (np.array([cnt[m][i] for m in mA], float) for i in (0, 1))
        # pair pattern totals by category, oriented so the first SNV is T when mixed
        tot = {"TT": np.zeros(4), "AA": np.zeros(4), "TA": np.zeros(4)}
        for r in prs:
            ci, cj = truth[r["mutation_i"]], truth[r["mutation_j"]]
            if {ci, cj} - {T, A}:
                continue
            v = np.array([int(r[x]) for x in ("n11", "n10", "n01", "n00")], float)
            if ci == cj:
                tot["TT" if ci == T else "AA"] += v
            elif ci == T:
                tot["TA"] += v
            else:
                tot["TA"] += v[[0, 2, 1, 3]]
        allp = tot["TT"] + tot["AA"] + tot["TA"]
        # counts only
        cT, cA = binom_ll(kT, nT, GT, t), binom_ll(kA, nA, GA, t)
        cM = binom_ll(np.concatenate([kT, kA]), np.concatenate([nT, nA]), GA, t)
        # pairs: same-clone pattern (11, 0, 0, 00) for a clone at CCF c
        def same(c, v):
            return v[0] * lp(t * c) + (v[1] + v[2]) * lp(0 * c) + v[3] * lp(1 - t * c)
        pTT, pAA, pM = same(GT, tot["TT"]), same(GA, tot["AA"]), same(GA, allp)
        cTg, cAg = GT[:, None], GA[None, :]
        v = tot["TA"]   # T = ancestor of A: (11, T only, A only, 00) = (t cA, t (cT - cA), 0, 1 - t cT)
        pTA = v[0] * lp(t * cAg) + v[1] * lp(t * (cTg - cAg)) + v[2] * lp(0 * cAg) + v[3] * lp(1 - t * cTg)
        ncount = len(mT) + len(mA)
        pen = 2 * math.log(ncount)
        stat_c = 2 * (cT.max() + cA.max() - cM.max())
        split = cT[:, None] + cA[None, :] + pTT[:, None] + pAA[None, :] + pTA
        stat_cp = 2 * (split.max() - (cM + pM).max())
        i, j = np.unravel_index(split.argmax(), split.shape)
        rows.append(dict(tree=s, clone=A, ccf=ccf[A], gap=round(1 - ccf[A], 4), n_A=len(mA), n_T=len(mT),
                         share_A=round(len(mA) / len(truth), 4), pairs_TA=int(v.sum() > 0 and sum(
                             1 for r in prs if {truth[r["mutation_i"]], truth[r["mutation_j"]]} == {T, A})),
                         reads_Tonly=int(v[1]), reads_TA=int(v.sum()), stat_counts=round(stat_c, 2),
                         stat_counts_pairs=round(stat_cp, 2), threshold=round(pen, 2),
                         est_cT=GT[i], est_cA=GA[j]))

with open(HERE / "per_clone.tsv", "w") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)


def rep(label, g):
    if not g:
        return
    sc = sum(r["stat_counts"] > r["threshold"] for r in g)
    sp = sum(r["stat_counts_pairs"] > r["threshold"] for r in g)
    print(f"{label:<28} n={len(g):>3}  counts {sc:>3} ({100*sc/len(g):5.1f}%)  counts+pairs {sp:>3} ({100*sp/len(g):5.1f}%)"
          f"  median T-A SNV pairs {st.median(r['pairs_TA'] for r in g):.0f}")


print("Trunk-adjacent clones (parent = trunk, 1 - CCF < 0.1), 300 trees, 60x, purity 0.9, 5.3 SNV/Mb, read 33 kb")
rep("all", rows)
for lo, hi, lab in ((0, .05, "gap <0.05"), (.05, .1, "gap 0.05-0.1")):
    rep(lab, [r for r in rows if lo <= r["gap"] < hi])
for lo, hi, lab in ((0, .05, "SNV share <5%"), (.05, .15, "SNV share 5-15%"), (.15, 1, "SNV share >=15%")):
    rep(lab, [r for r in rows if lo <= r["share_A"] < hi])
for lo, hi, lab in ((0, 1, "T-A SNV pairs 0"), (1, 5, "T-A SNV pairs 1-4"), (5, 10**9, "T-A SNV pairs >=5")):
    rep(lab, [r for r in rows if lo <= r["pairs_TA"] < hi])
