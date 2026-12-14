#!/usr/bin/env python3
"""P1 (C3 cheap probe): in diplosim truth, do per-clone SNV counts / CCFs predict
sibling vs parent-child for sum-rule-ambiguous clone pairs?
usage: python3 -I p1_pairs.py <L36 dir> <first> <last> <out dir>
Pairs (A, B), CCF_B <= CCF_A, A not trunk, true relation A=parent(B) ("child", y=1)
or parent(A)=parent(B) ("sibling", y=0). Ambiguous = both placements of B's subtree
(child of A; child of parent(A)) satisfy the full sum rule (tol 0.005)."""
import sys, os, csv, math
from collections import Counter, defaultdict
import numpy as np

TOL = 0.005
root_dir, first, last, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]


def sum_rule_ok(par, ccf):
    kids = defaultdict(float)
    for c, p in par.items():
        if p != 'root':
            kids[p] += ccf[c]
    return all(kids[p] <= ccf[p] + TOL for p in kids)


rows = []
for s in range(first, last + 1):
    d = f"{root_dir}/s{s}/in"
    par, ccf = {}, {}
    with open(f"{d}/truth_tree.tsv") as f:
        for r in csv.DictReader(f, delimiter='\t'):
            par[r['clone']] = r['parent']; ccf[r['clone']] = float(r['true_ccf'])
    with open(f"{d}/truth.tsv") as f:
        n = Counter(r['clone'] for r in csv.DictReader(f, delimiter='\t'))
    K = len(par)
    for A in par:
        if par[A] == 'root':
            continue
        P = par[A]
        for B in par:
            if B == A or ccf[B] > ccf[A] + 1e-12:
                continue
            if par[B] == A:
                y = 1
            elif par[B] == P:
                y = 0
            else:
                continue
            alt_child = dict(par); alt_child[B] = A
            alt_sib = dict(par); alt_sib[B] = P
            amb = sum_rule_ok(alt_child, ccf) and sum_rule_ok(alt_sib, ccf)
            simple = (ccf[A] + ccf[B] <= ccf[P] + TOL)
            rows.append(dict(seed=s, K=K, A=A, B=B, P=P, y=y, amb=int(amb), simple=int(simple),
                             nA=n[A], nB=n[B], nP=n[P], ccfA=ccf[A], ccfB=ccf[B], ccfP=ccf[P]))

os.makedirs(out, exist_ok=True)
keys = list(rows[0])
with open(f"{out}/pairs_all.tsv", "w") as f:
    f.write("\t".join(keys) + "\n")
    for r in rows:
        f.write("\t".join(str(r[k]) for k in keys) + "\n")


def feats(r, which):
    la, lb = math.log(r['nA'] + 1), math.log(r['nB'] + 1)
    snv = [la, lb, la - lb]
    cc = [r['ccfA'], r['ccfB'], r['ccfA'] - r['ccfB'], r['ccfP'] - r['ccfA'] - r['ccfB'], r['ccfB'] / r['ccfA']]
    return {'snv': snv, 'ccf': cc, 'both': snv + cc}[which]


def fit(X, y, lam=1e-2):
    X = np.c_[np.ones(len(X)), X]; w = np.zeros(X.shape[1])
    for _ in range(100):
        p = 1 / (1 + np.exp(-X @ w)); W = p * (1 - p) + 1e-9
        H = X.T @ (X * W[:, None]) + lam * np.eye(len(w)); g = X.T @ (p - y) + lam * w
        step = np.linalg.solve(H, g); w -= step
        if np.abs(step).max() < 1e-8:
            break
    return w


def auc(score, y):
    from scipy.stats import rankdata
    rk = rankdata(score); n1 = y.sum(); n0 = len(y) - n1
    return (rk[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def cv_auc(sub, which, folds=5, reps=20):
    X = np.array([feats(r, which) for r in sub]); y = np.array([r['y'] for r in sub], float)
    mu, sd = X.mean(0), X.std(0) + 1e-12; X = (X - mu) / sd
    seeds = sorted({r['seed'] for r in sub}); sidx = np.array([r['seed'] for r in sub])
    res = []
    for rep in range(reps):
        rng = np.random.default_rng(rep); perm = rng.permutation(seeds)
        fold_of = {s: i % folds for i, s in enumerate(perm)}
        f = np.array([fold_of[s] for s in sidx]); sc = np.zeros(len(y))
        for k in range(folds):
            tr, te = f != k, f == k
            w = fit(X[tr], y[tr]); sc[te] = np.c_[np.ones(te.sum()), X[te]] @ w
        res.append(auc(sc, y))
    return float(np.mean(res)), float(np.std(res))


lines = []
for name, sub in [("ambiguous (full sum rule)", [r for r in rows if r['amb']]),
                  ("ambiguous, CCF_B < 0.1", [r for r in rows if r['amb'] and r['ccfB'] < 0.1]),
                  ("simple rule (task wording)", [r for r in rows if r['simple']]),
                  ("all sib/child pairs", rows)]:
    ys = [r['y'] for r in sub]
    lines.append(f"## {name}: n={len(sub)} child={sum(ys)} sibling={len(ys)-sum(ys)} trees={len({r['seed'] for r in sub})}")
    for which in ("snv", "ccf", "both"):
        m, sd = cv_auc(sub, which)
        lines.append(f"  AUC[{which}] = {m:.3f} (sd over 20 CV repeats {sd:.3f})")
    for lab, yy in (("child", 1), ("sibling", 0)):
        g = [r for r in sub if r['y'] == yy]
        if g:
            lines.append(f"  {lab}: median nA {np.median([r['nA'] for r in g]):.0f} nB {np.median([r['nB'] for r in g]):.0f} "
                         f"ccfA {np.median([r['ccfA'] for r in g]):.3f} ccfB {np.median([r['ccfB'] for r in g]):.3f} "
                         f"ccfA-ccfB {np.median([r['ccfA']-r['ccfB'] for r in g]):.3f} slack {np.median([r['ccfP']-r['ccfA']-r['ccfB'] for r in g]):.3f}")
fails = {3006, 3027, 3032, 3065, 3066, 3080}
lines.append("## SC4 failure trees (s3006 3027 3032 3065 3066 3080), ambiguous pairs:")
for r in rows:
    if r['seed'] in fails and r['amb']:
        lines.append(f"  s{r['seed']} A{r['A']}(n{r['nA']},ccf{r['ccfA']:.3f}) B{r['B']}(n{r['nB']},ccf{r['ccfB']:.3f}) P ccf {r['ccfP']:.3f} true={'child' if r['y'] else 'sibling'}")
open(f"{out}/auc.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
