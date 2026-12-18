"""Is a missed / extra split a search failure or the data? For K=2->3 (or K_true-1 -> K_true): T found by the SC4 search vs T reachable from the
true labels and parameters (diagnosis only, reads truth). usage: python3 search.py <set/sN>"""
import sys, csv
import numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/sc4')
import sc4 as S
W = '/bip8_disk/boyu114/autoexp_20261218_data/sets/' + sys.argv[1]; T = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
ids, a, n, pairs = S.load(W + '/work/sc4'); P = np.array(pairs, float).reshape(-1, 6); st = S.Struct(len(a), P[:, 0].astype(int), P[:, 1].astype(int)); d = S.Data(a, n, P[:, 2:], st); rng = np.random.default_rng(S.SEED)
tc = {r['mutation_id']: r['clone'] for r in T(W + '/in/truth.tsv')}; tt = T(W + '/in/truth_tree.tsv'); ccf = {r['clone']: float(r['true_ccf']) for r in tt}; pa = {r['clone']: r['parent'] for r in tt}
vis = sorted([k for k in ccf if sum(tc[m] == k for m in ids) >= 5], key=lambda k: -ccf[k])
def up(k):
    k = pa[k]
    while k != 'root' and k not in vis: k = pa[k]
    return -1 if k == 'root' else vis.index(k)
par = [up(k) for k in vis]; near = lambda k: k if k in vis else min(vis, key=lambda v: abs(ccf[v] - ccf[k])); z = np.array([vis.index(near(tc[m])) for m in ids])
path = []; f = S.em(d, [-1], 0.0, c=[1.0], w=[1.0]); fs = [f]
for K in range(2, len(vis) + 2): f = S.fit_next(d, f, 0.0, rng); fs.append(f)
S.TOL = 1e-6
t1 = S.em(d, par, 0.0, z0=z, iters=2000); t2 = S.em(d, par, 0.0, c=[ccf[k] for k in vis], w=np.bincount(z) / len(z), iters=2000); tb = max((t1, t2), key=lambda q: q.F); K = len(vis)
disc = sum(1 for i, j, *c in pairs if z[i] != z[j] and 0 not in (z[i], z[j]) and (c[1] or c[2])); cr = sum(1 for i, j, *c in pairs if z[i] != z[j] and 0 not in (z[i], z[j]) and sum(c))
print(sys.argv[1], 'K', K, 'ccf', [round(ccf[k], 3) for k in vis], 'SNV', np.bincount(z).tolist(), f'| T(K-1->K) search {2*(fs[K-1].F-fs[K-2].F):.1f} truth-start {2*(tb.F-fs[K-2].F):.1f} at {[round(float(x),3) for x in tb.c]} | T(K->K+1) search {2*(fs[K].F-fs[K-1].F):.1f} extra at {[round(float(x),3) for x in fs[K].c]} w {[round(float(x),3) for x in fs[K].w]} | sub-sub pairs {cr} with one-sided reads {disc}')
