"""Same window MLE on HCC1395 BL germline hets (random 100k sites, depth >= 20)."""
import numpy as np, importlib.util, sys
from scipy.stats import betabinom
t = np.loadtxt('/bip8_disk/boyu114/autoexp_20261209_data/hcc1395_normal_het_noaf.tsv', skiprows=1, dtype=int)
rng = np.random.default_rng(4); t = t[rng.choice(len(t), 100000, replace=False)]
R, A = t[:, 0], t[:, 1]; d = R + A; ok = d >= 20; A, d = A[ok], d[ok]
grid = np.array([0.002, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.012, 0.014, 0.016, 0.02])
def fit(a, dd, lo, hi):
    v = a / dd; m = (v >= lo) & (v <= hi); a, dd = a[m], dd[m]; p = a.sum() / dd.sum(); ll = []
    for r in grid:
        k = (1 - r) / r; al, be = p * k, (1 - p) * k; Z = {}
        for D in np.unique(dd):
            ks = np.arange(int(np.ceil(lo * D - 1e-9)), int(np.floor(hi * D + 1e-9)) + 1); Z[D] = betabinom.pmf(ks, D, al, be).sum()
        ll.append((betabinom.logpmf(a, dd, al, be) - np.log([Z[D] for D in dd])).sum())
    return m.sum(), grid[int(np.argmax(ll))]
for w in ((0.15, 0.85), (0.25, 0.75), (0.3, 0.7)): print('HCC1395 window', w, fit(A, d, *w))
