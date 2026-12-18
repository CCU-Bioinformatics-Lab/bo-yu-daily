"""v3: null = the 2-clone model closest to the TRUTH (merged CCF = weighted mean), not the one fitted to this draw (that leaked the
sampling shift of the mean into the power). No global search. v2: labels fixed at the truth (the actual pairs), EM run to convergence (TOL 1e-7) from a (c1,c2) grid.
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
def F(x, par, c, w):
    c = np.asarray(c, float); Psi = x.cnt @ np.log(S.qtensor(c, S.anc(par), 0.0)).reshape(-1, 4).T
    return x.st.estep(S.unary(x, c, w), Psi, len(par))[0]
def sim(par, c, z):
    p = S.pr(np.asarray(c)[z]); ni = d.n.astype(int); x = rng.binomial(ni, p); b = x == 0
    while b.any(): x[b] = rng.binomial(ni[b], p[b]); b = x == 0
    Q = S.qtensor(c, S.anc(par), 0.0)
    cnt = np.array([rng.multinomial(int(t), Q[z[s], z[u]]) for t, s, u in zip(d.ntot, st.pi, st.pj)], float).reshape(-1, 4)
    return S.Data(x.astype(float), d.n, cnt, st)
c2 = np.array([1.0, np.rint(1000 * float(m @ c[1:])) / 1000]); w2 = np.array([w[0], 1 - w[0]])
stat = lambda x: 2 * (F(x, par, c, w) - F(x, [-1, 0], c2, w2))
N = 1000
null = np.array([stat(sim([-1, 0], c2, np.minimum(z0, 1))) for _ in range(N)]); alt = np.array([stat(sim(par, c, z0)) for _ in range(N)])
pw = lambda al: np.mean(alt > np.quantile(null, 1 - al)); ob = stat(d)
e = np.array([{z0[x], z0[y]} == {1, 2} for x, y in zip(st.pi, st.pj)]) if len(st.pi) else np.zeros(0, bool)
print(f's{s}', [round(float(x), 3) for x in c], 'SNV', np.bincount(z0).tolist(), f'| cross pairs {e.sum()} | observed p {np.mean(null >= ob):.3f} | best possible power: a=.05 {pw(.05):.2f} a=.20 {pw(.2):.2f}')
