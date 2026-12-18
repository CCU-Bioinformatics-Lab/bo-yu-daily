"""Ceiling for ANY K test (VAF + read pairs, all SNVs with alt >= 1): most powerful simple-vs-simple test, true 3-clone parameters vs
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
m = w[1:] / w[1:].sum(); f2 = S.em(d, [-1, 0], 0.0, c=[1.0, float(m @ c[1:])], w=[w[0], 1 - w[0]])
f3t = S.em(d, par, 0.0, c=c, w=w, iters=400)
f3s = S.fit_next(d, f2, 0.0, rng)
def F(x, par, c, w):
    c = np.asarray(c, float); Psi = x.cnt @ np.log(S.qtensor(c, S.anc(par), 0.0)).reshape(-1, 4).T
    return x.st.estep(S.unary(x, c, w), Psi, len(par))[0]
tru = S.Fit(0, c, w, par, None); stat = lambda x: 2 * (F(x, par, c, w) - F(x, [-1, 0], f2.c, f2.w))
null = np.array([stat(S.simulate(d, f2, 0.0, rng)) for _ in range(400)]); alt = np.array([stat(S.simulate(d, tru, 0.0, rng)) for _ in range(400)])
pw = lambda al: np.mean(alt > np.quantile(null, 1 - al))
print(f's{s} truth', [round(float(x), 3) for x in c], f'| LR from truth start {2*(f3t.F-f2.F):.1f} | LR by SC4 search {2*(f3s.F-f2.F):.1f} | observed NP stat {stat(d):.1f} p {np.mean(null >= stat(d)):.3f} | best possible power a=.05 {pw(.05):.2f} a=.20 {pw(.2):.2f}')
