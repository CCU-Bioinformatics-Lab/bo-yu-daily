"""How many times more SNVs are needed (r x 1,2,3,5,10,20,50) for the test of ident_n.py: as ident2.py, but data drawn from and scored with the M6 noise model (bad sites, site spread, direction-specific errors,
each read counted once). Labels, depths and read-pair coverage fixed at the actual noisy data set. usage: python3 ident_n.py <W>  -> stdout, one line per pair of clones"""
import sys, csv, itertools, os
import numpy as np
from scipy.special import logsumexp
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261218/m6'); import m6 as m
S = m.A; W = sys.argv[1]; N = 200; T = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
tc = {r['mutation_id']: r['clone'] for r in T(W + '/in/truth.tsv')}; tt = T(W + '/in/truth_tree.tsv'); ccf = {r['clone']: float(r['true_ccf']) for r in tt}; pa = {r['clone']: r['parent'] for r in tt}
ids0, a0, n0, pairs = S.load(W); cnt = {k: sum(tc[x] == k for x in ids0) for k in ccf}; vis = sorted([k for k in ccf if cnt[k] >= 5], key=lambda k: (-ccf[k], k))
def up(k):
    k = pa[k]
    while k != 'root' and k not in vis: k = pa[k]
    return -1 if k == 'root' else vis.index(k)
par = [up(k) for k in vis]; c = np.array([max(ccf[k], .001) for k in vis]); keepi = [i for i, x in enumerate(ids0) if tc[x] in vis and n0[i] > 0]; ix = {i: q for q, i in enumerate(keepi)}
z = np.array([vis.index(tc[ids0[i]]) for i in keepi]); a, n = np.maximum(a0[keepi], 1), n0[keepi]; pr = [(ix[i], ix[j], q) for i, j, *q in pairs if i in ix and j in ix and sum(q)]
st = S.Struct(len(a), [p[0] for p in pr], [p[1] for p in pr]); cn = np.array([p[2] for p in pr], float).reshape(-1, 4); d0 = S.Data(a, n, cn, st); rng = np.random.default_rng(20261218); w = np.bincount(z, minlength=len(vis)) / len(z)
class _R:                                                             # rng whose label draw returns the fixed labels
    def __init__(s, z): s.z = z
    def choice(s, *q, **k): return s.z
    def __getattr__(s, x): return getattr(rng, x)
sim = lambda par, c, w, z: m.simulate(d0, S.Fit(0, np.asarray(c, float), w, list(par), None), m.EA, _R(z))
def F(d, par, c, w):
    K = len(par); P = logsumexp(m.psi(d, c, S.anc(par), m.EA), 0) if len(d.cnt) else np.zeros((0, K * K)); return d.st.estep(S.unary(d, np.asarray(c, float), w), P, K)[0]
bad, mn = [], 1.0; A = [sim(par, c, w, z) for _ in range(N)] if len(vis) > 1 else []
for i, j in itertools.combinations(range(len(vis)), 2):
    if c[i] - c[j] > .5: continue
    keep = [k for k in range(len(vis)) if k != j]; new = {k: q for q, k in enumerate(keep)}; new[j] = new[i]; c2 = c[keep].copy(); c2[new[i]] = 1.0 if par[i] == -1 else (cnt[vis[i]] * c[i] + cnt[vis[j]] * c[j]) / (cnt[vis[i]] + cnt[vis[j]])
    z2 = np.array([new[k] for k in z]); m_ = len(keep); w2 = np.bincount(z2, minlength=m_) / len(z); root = new[0]; cand = []
    for q in itertools.product(range(m_), repeat=m_):
        q = [-1 if k == root else x for k, x in enumerate(q)]
        if any(x == k for k, x in enumerate(q)) or q in cand: continue
        ok = True
        for k in range(m_):
            x, h = k, 0
            while x != -1 and h <= m_: x = q[x]; h += 1
            ok &= h <= m_
        if ok and all(sum(c2[x] for x in range(m_) if q[x] == k) <= c2[k] + .02 for k in range(m_)): cand.append(q)
    p2 = min(cand, key=lambda q: np.mean([F(d, par, c, w) - F(d, q, c2, w2) for d in A[:10]])); f = lambda d: F(d, par, c, w) - F(d, p2, c2, w2)
    la = np.array([f(d) for d in A]); l0 = np.array([f(sim(p2, c2, w2, z2)) for _ in range(N)]); o = []
    for r in (1, 2, 3, 5, 10, 20, 50):                                  # r independent copies of the marker set = r times as many SNVs; log-likelihood ratios add up
        x = rng.choice(la, (4000, r)).sum(1); y = rng.choice(l0, (4000, r)).sum(1); o.append(float(np.mean(x > np.quantile(y, .95))))
    print(W.split('sets/')[1], vis[i], vis[j], round(c[i], 3), round(c[j], 3), cnt[vis[i]], cnt[vis[j]], *[round(q, 2) for q in o], sep='\t', flush=True)
