"""Truncation-aware beta-binomial MLE of rho (p fixed at pooled mean) for VAF windows; same on simulated BB(0.02) and BB(0.01)."""
import numpy as np
from scipy.stats import betabinom
x = np.genfromtxt('autoexp/20261209/verify_3/hg008_np_sites_counts.tsv', skip_header=1, dtype=None, encoding=None)
R = np.array([t[2] for t in x], float); A = np.array([t[3] for t in x], float); d = R + A
ok = d >= 20; A, d = A[ok].astype(int), d[ok].astype(int)
grid = np.array([0.002, 0.004, 0.006, 0.008, 0.01, 0.012, 0.014, 0.016, 0.018, 0.02, 0.024, 0.028, 0.035])
def fit(a, dd, lo, hi):
    v = a / dd; m = (v >= lo) & (v <= hi); a, dd = a[m], dd[m]; p = a.sum() / dd.sum()
    ud = np.unique(dd); ll = []
    for r in grid:
        k = (1 - r) / r; al, be = p * k, (1 - p) * k
        # normaliser per depth: P(lo <= X/d <= hi)
        Z = {}
        for D in ud:
            ks = np.arange(int(np.ceil(lo * D - 1e-9)), int(np.floor(hi * D + 1e-9)) + 1)
            Z[D] = betabinom.pmf(ks, D, al, be).sum()
        ll.append((betabinom.logpmf(a, dd, al, be) - np.log([Z[D] for D in dd])).sum())
    ll = np.array(ll); return m.sum(), grid[ll.argmax()]
rng = np.random.default_rng(3)
def sim(r):
    q = rng.beta(0.49 * (1 - r) / r, 0.51 * (1 - r) / r, len(d)); return rng.binomial(d, q)
for lo, hi in ((0.15, 0.85), (0.25, 0.75), (0.3, 0.7)):
    s1 = fit(sim(0.02), d, lo, hi)[1]; s2 = fit(sim(0.01), d, lo, hi)[1]
    n, r = fit(A, d, lo, hi)
    print(f'window {lo}-{hi}: data n {n} rho_MLE {r}  | sim BB0.02 -> {s1}, BB0.01 -> {s2}')
med = np.median(d); mid = (d >= 0.7 * med) & (d < 1.3 * med)
for lo, hi in ((0.15, 0.85), (0.3, 0.7)):
    print(f'depth 0.7-1.3x, window {lo}-{hi}:', fit(A[mid], d[mid], lo, hi))
