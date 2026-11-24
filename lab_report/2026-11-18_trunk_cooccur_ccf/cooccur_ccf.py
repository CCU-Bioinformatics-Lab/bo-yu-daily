"""Estimate the near-trunk group's CCF from read co-occurrence (README §3; rules written before the run).

python3 cooccur_ccf.py /bip8_disk/boyu114/trunk_adj_cooccur_2026-11-18 > summary.txt   (writes per_tree.tsv)
Reuses em/fit/read/match from ../2026-11-18_trunk_anchor_em/anchor_em.py with the same seeds.
"""
import csv
import math
import statistics as st
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-11-18_trunk_anchor_em"))
import anchor_em as AE  # noqa: E402  (reads sys.argv[1] as ROOT)

ROOT = AE.ROOT
EPS = 0.01 / 4
GC = np.round(np.arange(0.50, 1.0 + 1e-9, 0.002), 6)
GP = np.round(np.arange(0.0, 1.0 + 1e-9, 0.01), 6)
PREV = {r["tree"]: r for r in csv.DictReader(open(HERE.parent / "2026-11-18_trunk_anchor_em/per_tree.tsv"), delimiter="\t")}


def binom(x, m, p):
    return x * math.log(p) + (m - x) * math.log(1 - p)


def one(s):
    rng = np.random.default_rng(s)
    W = ROOT / f"in{s}"
    tt = AE.read(W / "truth_tree.tsv")
    par = {r["clone"]: r["parent"] for r in tt}
    tccf = {r["clone"]: float(r["true_ccf"]) for r in tt}
    T = next(c for c in par if par[c] == "root")
    adj = [c for c in par if par[c] == T and 1 - tccf[c] < 0.1]
    ids, ks, ns, t = [], [], [], None
    for r in AE.read(W / "data_hp.tsv"):
        t = float(r["tumour_content"])
        h = "1" if r["snv_hp"] == "HP1" else "2"
        ids.append(r["mutation_id"]); ks.append(int(r[f"alt_hp{h}"])); ns.append(int(r[f"ref_hp{h}"]) + int(r[f"alt_hp{h}"]))
    prs = AE.read(W / "pairs.tsv")
    anchor = set()
    for r in prs:
        if int(r["n01"]) >= 1:
            anchor.add(r["mutation_i"])
        if int(r["n10"]) >= 1:
            anchor.add(r["mutation_j"])
    k, n = np.array(ks, float), np.array(ns, float)
    mask = np.array([m in anchor for m in ids])
    # same call order as anchor_em.one(): anchor version first, K = 1..8, same rng
    fits = {K: AE.fit(k, n, t, mask, K, rng) for K in range(1, len(tccf) + AE.KMAX_EXTRA + 1)}
    bic = {K: -2 * fits[K][0] + (2 * K - 2) * math.log(len(k)) for K in fits}
    K = min(bic, key=bic.get)
    _, f, lab = fits[K]
    ccfs = ",".join(f"{x:.3f}" for x in f)
    assert ccfs == PREV[str(s)]["anchor_bic_ccfs"], (s, ccfs, PREV[str(s)]["anchor_bic_ccfs"])
    near = [j for j in range(1, len(f)) if 0.85 <= f[j] < 1.0 and (lab == j).sum() > 0]
    row = dict(tree=s, true_adj_ccf=",".join(f"{tccf[c]:.4f}" for c in adj), em_near=",".join(f"{f[j]:.3f}" for j in near))
    if not near:
        return {**row, "n_N": 0}
    idx = {m: i for i, m in enumerate(ids)}
    inN = {m for m in ids if lab[idx[m]] in near}
    S = inN | {m for m in ids if lab[idx[m]] == 0}
    em_best = min((f[j] for j in near), key=lambda x: min([abs(x - tccf[c]) for c in adj] or [0]))
    xs, ms = {}, {}
    for r in prs:
        a, b = r["mutation_i"], r["mutation_j"]
        if a not in S or b not in S:
            continue
        n11, n10, n01 = int(r["n11"]), int(r["n10"]), int(r["n01"])
        ms[b] = ms.get(b, 0) + n11 + n10; xs[b] = xs.get(b, 0) + n10   # partner a alt; b ref = n10
        ms[a] = ms.get(a, 0) + n11 + n01; xs[a] = xs.get(a, 0) + n01
    js = [j for j in ms if ms[j] > 0]
    truth = {r["mutation_id"]: r["clone"] for r in AE.read(W / "truth.tsv")}   # diagnosis only, not used to estimate
    pos = [j for j in js if xs[j] > 0]
    row.update(diag_xpos=len(pos), diag_xpos_A=sum(truth[j] in adj for j in pos),
               diag_xpos_trunk=sum(truth[j] == T for j in pos),
               diag_xpos_other=sum(truth[j] not in adj and truth[j] != T for j in pos),
               diag_x_reads_A=sum(xs[j] for j in pos if truth[j] in adj),
               diag_x_reads_other=sum(xs[j] for j in pos if truth[j] not in adj and truth[j] != T),
               diag_other_ccf=",".join(sorted({f"{tccf[truth[j]]:.2f}" for j in pos if truth[j] not in adj and truth[j] != T})))
    row.update(n_N=len(inN), n_fixed1=int((lab == 0).sum()), n_S_with_pairs=len(js),
               reads_m=sum(ms[j] for j in js), reads_x=sum(xs[j] for j in js), em_ccf=round(em_best, 3))
    if not js:
        return {**row, "kept": 0}
    X = np.array([xs[j] for j in js], float); M = np.array([ms[j] for j in js], float)
    lt = X * math.log(EPS) + (M - X) * math.log(1 - EPS)
    null, best = lt.sum(), -np.inf
    for c in GC:
        for p in GP[1:-1]:
            q = min(max((1 - c) * (1 - p), EPS), 1 - 1e-9)
            la = X * math.log(q) + (M - X) * math.log(1 - q)
            v = np.logaddexp(math.log(p) + la, math.log(1 - p) + lt).sum()
            if v > best:
                best, bc, bp = v, c, p
    stat, thr = 2 * (best - null), 2 * math.log(len(S))
    row.update(c_hat=bc, pi_hat=bp, stat=round(stat, 2), threshold=round(thr, 2), kept=int(stat > thr))
    return row


if __name__ == "__main__":
    with Pool(16) as p:
        rows = p.map(one, range(101, 401))
    keys = []
    for r in rows:
        keys += [k_ for k_ in r if k_ not in keys]
    with open(HERE / "per_tree.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", restval=""); w.writeheader(); w.writerows(rows)
    adj = [r for r in rows if r["true_adj_ccf"]]
    non = [r for r in rows if not r["true_adj_ccf"]]
    print(f"300 trees; {len(adj)} with a trunk-adjacent clone. N = anchor-BIC components with CCF 0.85-1.0 (merged).")
    print(f"false positives (no adjacent clone): N present {sum(r['n_N'] > 0 for r in non)}/{len(non)}, kept by co-occurrence test {sum(r.get('kept', 0) for r in non)}/{len(non)}")
    for lab_, lo, hi in (("all", 0, 1), ("gap < 0.05", 0, .05), ("gap 0.05-0.1", .05, .1)):
        g = [r for r in adj if lo <= 1 - float(r["true_adj_ccf"].split(",")[0]) < hi]
        tc = lambda r: float(r["true_adj_ccf"].split(",")[0])
        em_ok = sum(r["n_N"] > 0 and "em_ccf" in r and abs(r["em_ccf"] - tc(r)) <= 0.05 for r in g)
        co_ok = sum(r.get("kept", 0) == 1 and abs(r["c_hat"] - tc(r)) <= 0.05 for r in g)
        nN = sum(r["n_N"] > 0 for r in g); nk = sum(r.get("kept", 0) == 1 for r in g)
        bias_em = [r["em_ccf"] - tc(r) for r in g if "em_ccf" in r]
        bias_co = [r["c_hat"] - tc(r) for r in g if r.get("kept", 0) == 1]
        print(f"{lab_:<13} n={len(g):>2}  N present {nN:>2}  kept {nk:>2} | CCF within 0.05: count-EM {em_ok:>2}"
              f" ({100*em_ok/len(g):4.0f}%)  co-occurrence {co_ok:>2} ({100*co_ok/len(g):4.0f}%)"
              f" | bias median EM {st.median(bias_em) if bias_em else float('nan'):+.3f}  co {st.median(bias_co) if bias_co else float('nan'):+.3f}"
              f" | reads m median {st.median([r.get('reads_m', 0) for r in g if r['n_N']]) if nN else 0}"
              f" | fixed-1 SNVs median {st.median([r['n_fixed1'] for r in g if r['n_N']]) if nN else 0}")
