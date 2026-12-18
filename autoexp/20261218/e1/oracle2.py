"""v2: labels fixed at the truth (the actual pairs), EM run to convergence (TOL 1e-7) from a (c1,c2) grid.
Ceiling for ANY K test (VAF + read pairs, all SNVs with alt >= 1): most powerful simple-vs-simple test, true 3-clone parameters vs
the 2-clone model closest to the data. Also the LR that SC4's search finds vs the LR reachable from the truth start (search failure?).
usage: python3 oracle.py <seed>   -> one line"""
import sys, csv
import numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/sc4')
import sc4 as S
s = int(sys.argv[1]); D = '/bip8_disk/boyu114/feature_eval_20261212_data/'
T = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
ids, a, n, pairs = S.load(D + f'bayesk_20261217/sc4/raw/s{s}'); P = np.array(pairs, float).reshape(-1, 6)
st = S.Struct(len(a), P[:, 0].astype(int), P[:, 1].astype(int)); d = S.Data(a, n, P[:, 2:], st); rng = np.random.default_rng(s)
tc = {r['mutation_id']: r['clone'] for r in T(D + f'pairs/s{s}/in/truth.tsv')}; tt = T(D + f'pairs/s{s}/in/truth_tree.tsv')
o = [r['clone'] for r in sorted(tt, key=lambda r: -float(r['true_ccf']))]; c = np.array([float(r['true_ccf']) for r in sorted(tt, key=lambda r: -float(r['true_ccf']))])
par = [-1 if r == 'root' else o.index(r) for r in (next(x['parent'] for x in tt if x['clone'] == k) for k in o)]
w = np.array([sum(tc[m] == k for m in ids) for k in o], float); w /= w.sum()
S.TOL = 1e-7
z0 = np.array([o.index(tc[m]) for m in ids]); m = w[1:] / w[1:].sum()
f2 = S.em(d, [-1, 0], 0.0, c=[1.0, float(m @ c[1:])], w=[w[0], 1 - w[0]], iters=3000)
f3t = S.em(d, par, 0.0, c=c, w=w, iters=3000)
# global search: VAF-only profile over (c1 > c2), trunk pinned; weights by EM; best 6 polished on VAF + pairs for both shapes
g = np.unique(np.concatenate([np.arange(5, 999, 12), [999]])); L = d.LF
best = []
for x in range(len(g) - 1):
    for y in range(x):
        e = np.exp(L[:, [999, g[x], g[y]]] - L[:, [999, g[x], g[y]]].max(1, keepdims=True)); v = np.array([.5, .25, .25])
        for _ in range(40): r = e * v; r /= r.sum(1, keepdims=True); v = r.mean(0)
        best.append((np.log(e @ v).sum() + L[:, [999, g[x], g[y]]].max(1).sum(), g[x], g[y], v))
best.sort(key=lambda q: -q[0]); f3g = None
for _, x, y, v in best[:6]:
    for p in ([-1, 0, 1], [-1, 0, 0]):
        f = S.em(d, p, 0.0, c=[1.0, S.CG[x], S.CG[y]], w=np.maximum(v, 1e-4), iters=2000)
        if f3g is None or f.F > f3g.F: f3g = f
def F(x, par, c, w):
    c = np.asarray(c, float); Psi = x.cnt @ np.log(S.qtensor(c, S.anc(par), 0.0)).reshape(-1, 4).T
    return x.st.estep(S.unary(x, c, w), Psi, len(par))[0]
def sim(par, c, z):
    p = S.pr(np.asarray(c)[z]); ni = d.n.astype(int); x = rng.binomial(ni, p); b = x == 0
    while b.any(): x[b] = rng.binomial(ni[b], p[b]); b = x == 0
    Q = S.qtensor(c, S.anc(par), 0.0)
    cnt = np.array([rng.multinomial(int(t), Q[z[s], z[u]]) for t, s, u in zip(d.ntot, st.pi, st.pj)], float).reshape(-1, 4)
    return S.Data(x.astype(float), d.n, cnt, st)
stat = lambda x: 2 * (F(x, par, c, w) - F(x, [-1, 0], f2.c, f2.w))
null = np.array([stat(sim([-1, 0], f2.c, np.minimum(z0, 1))) for _ in range(400)]); alt = np.array([stat(sim(par, c, z0)) for _ in range(400)])
pw = lambda al: np.mean(alt > np.quantile(null, 1 - al)); ob = stat(d)
print(f's{s} truth', [round(float(x), 3) for x in c], f'| LR truth start {2*(f3t.F-f2.F):.1f} | LR global {2*(f3g.F-f2.F):.1f} at {[round(float(x),3) for x in f3g.c]} w {[round(float(x),2) for x in f3g.w]} | observed NP p {np.mean(null >= ob):.3f} | best possible power, actual pairs: a=.05 {pw(.05):.2f} a=.20 {pw(.2):.2f}')
