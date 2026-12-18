"""Which clones can ANY method separate? usage: python3 ident.py <W>  -> W/ident.tsv (one line).
For every pair of visible clones (>= 5 SNVs with own-HP alt >= 1): most powerful test (Neyman-Pearson) of the true model vs the model with the pair
merged (CCF = SNV-weighted mean), labels and read-pair coverage fixed at the actual ones, VAF + read pairs, false-split rate 5%, 300 draws each.
Pair is separable if power >= 0.95. K_sep = number of groups after joining all non-separable pairs.
v2 (2026-12-18, after independent verification): the merged clone may hang anywhere; among all sum-rule-feasible trees of the merged clones the one
closest to the truth (lowest mean LR over 20 draws) is the null. ident.py used one attachment only and called tree 22072 separable (power 1.00 vs 0.04).
Writes W/ident2.tsv. Columns: K_true (visible) K_any (clones with >= 1 such SNV) K_sep min_power pairs_not_separable"""
import sys, csv, itertools
import numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/sc4')
import sc4 as S
W = sys.argv[1]; N = 300; T = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
tc = {r['mutation_id']: r['clone'] for r in T(W + '/in/truth.tsv')}; tt = T(W + '/in/truth_tree.tsv')
ccf = {r['clone']: float(r['true_ccf']) for r in tt}; pa = {r['clone']: r['parent'] for r in tt}
obs = {}
for r in T(W + '/in/data_hp.tsv'):
    h = r['snv_hp'].lower()
    if h in ('hp1', 'hp2') and int(r['alt_' + h]) >= 1: obs[r['mutation_id']] = (int(r['alt_' + h]), int(r['alt_' + h]) + int(r['ref_' + h]))
cnt = {k: sum(tc[m] == k for m in obs) for k in ccf}; vis = sorted([k for k in ccf if cnt[k] >= 5], key=lambda k: (-ccf[k], k))
def up(k):
    k = pa[k]
    while k != 'root' and k not in vis: k = pa[k]
    return -1 if k == 'root' else vis.index(k)
par = [up(k) for k in vis]; c = np.array([max(ccf[k], 0.001) for k in vis]); ids = [m for m in obs if tc[m] in vis]; ix = {m: i for i, m in enumerate(ids)}
z = np.array([vis.index(tc[m]) for m in ids]); n = np.array([obs[m][1] for m in ids], float); ni = n.astype(int); a = np.array([obs[m][0] for m in ids], float)
pr = [(ix[r['mutation_i']], ix[r['mutation_j']], [int(r[x]) for x in ('n11', 'n10', 'n01', 'n00')]) for r in T(W + '/in/pairs.tsv') if r['mutation_i'] in ix and r['mutation_j'] in ix]
pr = [p for p in pr if sum(p[2])]
st = S.Struct(len(ids), [p[0] for p in pr], [p[1] for p in pr]); cn = np.array([p[2] for p in pr], float).reshape(-1, 4)
d0 = S.Data(a, n, cn, st); rng = np.random.default_rng(20261218); w = np.bincount(z, minlength=len(vis)) / len(z)
def F(d, par, c, w):
    Psi = d.cnt @ np.log(S.qtensor(c, S.anc(par), 0.0)).reshape(-1, 4).T if len(d.cnt) else np.zeros((0, len(par) ** 2))
    return d.st.estep(S.unary(d, c, w), Psi, len(par))[0]
def sim(par, c, z):
    p = S.pr(c[z]); x = rng.binomial(ni, p); b = x == 0
    while b.any(): x[b] = rng.binomial(ni[b], p[b]); b = x == 0
    Q = S.qtensor(c, S.anc(par), 0.0)
    q = np.array([rng.multinomial(int(t), Q[z[s], z[u]]) for t, s, u in zip(d0.ntot, st.pi, st.pj)], float).reshape(-1, 4)
    return S.Data(x.astype(float), n, q, st)
bad, mn = [], 1.0
A = [sim(par, c, z) for _ in range(N)] if len(vis) > 1 else []
for i, j in itertools.combinations(range(len(vis)), 2):
    if c[i] - c[j] > 0.5: continue                                  # trivially separable
    keep = [k for k in range(len(vis)) if k != j]; new = {k: q for q, k in enumerate(keep)}; new[j] = new[i]
    c2 = c[keep].copy(); c2[new[i]] = 1.0 if par[i] == -1 else (cnt[vis[i]] * c[i] + cnt[vis[j]] * c[j]) / (cnt[vis[i]] + cnt[vis[j]])
    z2 = np.array([new[k] for k in z]); w2 = np.bincount(z2, minlength=len(keep)) / len(z)
    root = new[0]; m_ = len(keep); cand = []
    for q in itertools.product(range(m_), repeat=m_):
        q = [-1 if k == root else x for k, x in enumerate(q)]
        if any(x == k for k, x in enumerate(q)): continue
        good = True
        for k in range(m_):
            x, h = k, 0
            while x != -1 and h <= m_: x = q[x]; h += 1
            good &= h <= m_
        if good and all(sum(c2[x] for x in range(m_) if q[x] == k) <= c2[k] + 0.02 for k in range(m_)) and q not in cand: cand.append(q)
    p2 = min(cand, key=lambda q: np.mean([F(d, par, c, w) - F(d, q, c2, w2) for d in A[:20]]))
    f = lambda d: F(d, par, c, w) - F(d, p2, c2, w2)
    nul = [f(sim(p2, c2, z2)) for _ in range(N)]; pw = float(np.mean(np.array([f(d) for d in A]) > np.quantile(nul, 0.95)))
    mn = min(mn, pw)
    if pw < 0.95: bad.append((i, j, pw))
g = list(range(len(vis)))
for i, j, _ in bad:
    a_, b_ = g[i], g[j]; g = [a_ if x == b_ else x for x in g]
open(W + '/ident2.tsv', 'w').write(f"{len(vis)}\t{sum(v > 0 for v in cnt.values())}\t{len(set(g))}\t{mn:.2f}\t" + ';'.join(f'{vis[i]}({c[i]:.3f},{cnt[vis[i]]})-{vis[j]}({c[j]:.3f},{cnt[vis[j]]}):{p:.2f}' for i, j, p in bad) + '\n')
