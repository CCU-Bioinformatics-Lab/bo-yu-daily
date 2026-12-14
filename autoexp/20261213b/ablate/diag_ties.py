"""Tie-rule diagnostic: replicate frozen scratch tree selection (imports scratch_method, no edits, writes nothing) and report
best-vs-runner-up tree score gaps. usage: python3 diag_ties.py <W>"""
import sys, numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/scratch')
import scratch_method as M
W = sys.argv[1]
ids, a, n, pairs = M.load(W); rng = np.random.default_rng(0); N = len(a); fits = {}
for K in range(1, M.KMAX + 1):
    ll, ccf, w = M.em(a, n, K, rng); fits[K] = (ll - 0.5 * (2 * (K - 1)) * np.log(N), ll, ccf, w)
K = max(fits, key=lambda k: fits[k][0]); _, _, ccf, w = fits[K]
z = (M.ll_mat(a, n, ccf) + np.log(w)[None, :]).argmax(1)
used = sorted(set(z)); used = used if 0 in used else [0] + used
ccf = ccf[used]; z = np.array([used.index(x) for x in z]); K = len(used)
sc = []
for par in M.trees(K):
    sl, cc = M.constrained_ccf(a, n, z, ccf, par); pl = M.pair_ll(pairs, z, cc, par)
    sc.append((sl + pl, sum(1 for k in range(1, K) if par[k] != 0), par))
sc.sort(key=lambda t: (round(t[0], 6), -t[1]), reverse=True)
gap = sc[0][0] - sc[1][0] if len(sc) > 1 else float('inf')
# tied group within 1e-6 / 0.5 of best: does it contain trees of differing chain count?
t6 = [t for t in sc if sc[0][0] - t[0] < 1e-6]; t5 = [t for t in sc if sc[0][0] - t[0] < 0.5]
print(W.split('/')[-1], K, len(sc), f'{gap:.3g}', len(t6), len({t[1] for t in t6}) > 1, len(t5), len({t[1] for t in t5}) > 1, sc[0][2], sc[1][2] if len(sc) > 1 else None, flush=True)
