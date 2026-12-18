"""Label-free Rv estimate (A7e): mixture over all SNVs of (trunk: c = 1, zero-truncated beta-binomial with variance Rv*E^2)
and (background: uniform VAF = beta-binomial(1,1)); pi by EM per grid value; Rv = argmax mixture log-lik over a grid.
usage: python3 est_rv.py <E> <W...>  -> prints W, Rv"""
import sys, csv, numpy as np
from scipy.special import gammaln as gl
E = float(sys.argv[1]); GRID = [0, 0.5, 1, 2, 3, 4, 6, 8, 12, 16, 24, 36]
def load(W):
    rows = list(csv.DictReader(open(f'{W}/in/data_hp.tsv'), delimiter='\t'))
    h = [r['snv_hp'][-1] if r['snv_hp'] != 'NA' else '1' for r in rows]
    a = np.array([int(r[f'alt_hp{x}']) for r, x in zip(rows, h)], float)
    n = a + np.array([int(r[f'ref_hp{x}']) for r, x in zip(rows, h)], float); return a, n
def lbb(a, n, p, v):
    rho = min(max(v / (p * (1 - p)), 1e-8), 0.5); t = (1 - rho) / rho; al, be = p * t, (1 - p) * t
    l = gl(n + 1) - gl(a + 1) - gl(n - a + 1) + gl(a + al) + gl(n - a + be) - gl(n + al + be) - gl(al) - gl(be) + gl(al + be)
    l0 = gl(n + be) - gl(n + al + be) - gl(be) + gl(al + be)
    return l - np.log1p(-np.exp(np.minimum(l0, -1e-12)))
for W in sys.argv[2:]:
    a, n = load(W); p = 1 - E
    bg = -np.log(n + 1) - np.log1p(-1 / (n + 1))   # uniform VAF, zero-truncated
    best = None
    for rv in GRID:
        lt = lbb(a, n, p, rv * E * E); pi = 0.5
        for _ in range(200):
            x = np.logaddexp(np.log(pi) + lt, np.log(1 - pi) + bg); r = np.exp(np.log(pi) + lt - x); pi = np.clip(r.mean(), 1e-6, 1 - 1e-6)
        ll = np.logaddexp(np.log(pi) + lt, np.log(1 - pi) + bg).sum()
        if best is None or ll > best[0]: best = (ll, rv, pi)
    print(W.split('/')[-1], best[1], round(best[2], 3))
