"""Small-clone cluster-count test (user 2026-12-17: 「做小 clone 群數檢定，先在原本 50 棵跑」). Clustering only.

Rule frozen before the first run (not tuned afterwards):
  data   : own-HP (alt, depth) of phased SNVs after the alt>=2 filter; likelihood = binomial truncated at alt >= 2 (as --precluster-min-alt 2)
  null   : K_HP-cluster mixture, K_HP and starting rates from haploclone (--precluster-min-alt 2), refit by EM
  alt    : the same K_HP clusters + ONE small cluster whose weight is limited to [5/N, 0.05] (N = phased SNVs; 0.05 ~ 50 of 1000 SNVs)
  test   : LR = 2*(ll_alt - ll_null); parametric bootstrap from the null fit (B = 200, same depths, truncated draws);
           add one cluster if LR > 95% quantile (alpha 0.05, one test per tree)
  combine: K_pair (pair_rule.py) if the pair rule added a cluster, else K_HP + small flag
Rates live on a grid (0.0025 .. 0.9975, step 0.005); the M-step picks the grid rate with the highest weighted truncated likelihood.
usage: python3 small_k.py <seed> <data_hp.alt2.tsv> <precluster.tsv> <K_pair> [B]  -> seed K_HP K_small K_combined LR q95
"""
import sys, csv
import numpy as np
from scipy.stats import binom

M, WMAX, B0, ALPHA = 2, 0.05, 200, 0.05
G = np.arange(0.0025, 1.0, 0.005)

def tll(a, n):  # [N, grid] truncated log-likelihood log P(a | n, p, a >= M)
    return binom.logpmf(a[:, None], n[:, None], G[None, :]) - np.log(np.maximum(binom.sf(M - 1, n[:, None], G[None, :]), 1e-300))

def em(L, ri, w, small=None, wmin=0.0, it=150):
    """L: [N, grid]; ri: grid indices of the rates; small: index of the weight-limited component"""
    ri, w = np.array(ri), np.array(w, float)
    for _ in range(it):
        X = L[:, ri] + np.log(np.maximum(w, 1e-300))[None, :]
        P = np.exp(X - X.max(1, keepdims=True)); P /= P.sum(1, keepdims=True)
        w = P.mean(0)
        if small is not None:
            ws = min(max(w[small], wmin), WMAX); rest = [k for k in range(len(w)) if k != small]
            w[rest] *= (1 - ws) / w[rest].sum(); w[small] = ws
        ri = (P.T @ L).argmax(1)
    X = L[:, ri] + np.log(np.maximum(w, 1e-300))[None, :]
    m = X.max(1); return ri, w, float((m + np.log(np.exp(X - m[:, None]).sum(1))).sum())

def fit_null(L, ri, w):
    return em(L, ri, w)

def fit_alt(L, null):
    ri0, w0, _ = null; N = L.shape[0]; wmin = 5 / N; best = None
    for j in range(len(ri0)):
        for d in (-0.3, -0.2, -0.15, -0.1, -0.05, 0.05, 0.1, 0.15, 0.2, 0.3):
            g = int(np.clip(ri0[j] + round(d / 0.005), 0, len(G) - 1))
            ws = max(0.02, wmin); w = np.append(w0 * (1 - ws), ws)
            res = em(L, np.append(ri0, g), w, small=len(ri0), wmin=wmin)
            if best is None or res[2] > best[2]: best = res
    return best

def draw(n, p, rng):  # binomial truncated at >= M by rejection
    a = rng.binomial(n, p); bad = a < M
    while bad.any():
        a[bad] = rng.binomial(n[bad], p[bad]); bad = a < M
    return a

def main():
    s, path, pre, kpair = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); B = int(sys.argv[5]) if len(sys.argv) > 5 else B0
    rng = np.random.default_rng(3000 + int(s))
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(pre), delimiter='\t')}
    a, n, c = [], [], []
    for r in csv.DictReader(open(path), delimiter='\t'):
        h = r['snv_hp']
        if h in ('HP1', 'HP2'):
            x = int(r['alt_' + h.lower()]); d = x + int(r['ref_' + h.lower()])
            if x >= M: a.append(x); n.append(d); c.append(cl[r['mutation_id']])
    a, n = np.array(a), np.array(n); ids = sorted(set(c)); khp = len(ids)
    ri = [int(np.abs(G - a[[x == q for x in c]].sum() / n[[x == q for x in c]].sum()).argmin()) for q in ids]
    w = np.array([c.count(q) for q in ids], float) / len(c)
    L = tll(a, n); null = fit_null(L, ri, w); alt = fit_alt(L, null); lr = 2 * (alt[2] - null[2])
    stats = []
    for _ in range(B):
        z = rng.choice(len(null[1]), size=len(n), p=null[1] / null[1].sum())
        ab = draw(n, G[null[0]][z], rng); Lb = tll(ab, n)
        nb = fit_null(Lb, null[0], null[1]); stats.append(2 * (fit_alt(Lb, nb)[2] - nb[2]))
    q = float(np.quantile(stats, 1 - ALPHA)); flag = int(lr > q)
    ksmall = khp + flag; kcomb = kpair if kpair > khp else ksmall
    print(f'{s} {khp} {ksmall} {kcomb} {lr:.2f} {q:.2f}', flush=True)

if __name__ == '__main__':
    main()
