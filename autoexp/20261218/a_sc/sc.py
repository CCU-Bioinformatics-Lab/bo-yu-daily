"""Probe A-sc: can a few single cells reveal the clone that bulk VAF + read pairs cannot? Blind method, bulk clusters given (hpr1 clustering).
Simulation: M cells drawn from the true clone proportions; each true SNV seen in a cell with prob s (PASS-call sensitivity), false call prob f.
Test per bulk cluster with >= 5 SNVs: model J=1 (cell has all or none of the cluster) vs J=2 (SNVs split in two groups u/v, cell state none/u only/both
or none/u/v), EM from 12 starts; LR vs 60 draws of the J=1 fit with the same s, f; add one clone if p <= 0.01 (one split per cluster).
usage: python3 sc.py <set> <seed> <M> <s> <f> [doublet frac]  -> seed K_true K_any K_sep hpr1 bulk+sc"""
import sys, csv, collections
import numpy as np
X = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; st, sd = sys.argv[1:3]; M, s, f = int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
W = f'{X}{st}/s{sd}'; T = lambda p: list(csv.DictReader(open(p), delimiter='\t')); rng = np.random.default_rng(int(sd) + 1000 * M)
DB = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0  # doublet fraction
tc = {r['mutation_id']: r['clone'] for r in T(W + '/in/truth.tsv')}; tt = T(W + '/in/truth_tree.tsv'); pa = {r['clone']: r['parent'] for r in tt}; ccf = {r['clone']: float(r['true_ccf']) for r in tt}
cl = {r['mutation_id']: r['cluster_id'] for r in T(W + '/work/run_hpr1.precluster.tsv')}; ids = list(cl); ks = list(ccf)
prop = np.array([max(0, ccf[k] - sum(ccf[x] for x in ks if pa[x] == k)) for k in ks]); prop /= prop.sum(); cell = rng.choice(len(ks), M, p=prop)
def has(c, m):
    while c != 'root':
        if c == m: return True
        c = pa[c]
    return False
H = np.array([[has(a, b) for b in ks] for a in ks]); H2 = H[cell] | (H[rng.choice(len(ks), M, p=prop)] & (rng.random(M) < DB)[:, None]); G = H2[:, [ks.index(tc[m]) for m in ids]]
Y = (rng.random(G.shape) < np.where(G, s, f)).astype(float); lab = np.array([cl[m] for m in ids])
L1, L0 = np.log([[1 - s, s], [1 - f, f]]), None
D1 = np.log(s / f); D0 = np.log((1 - s) / (1 - f))
lse = lambda a, ax: a.max(ax) + np.log(np.exp(a - a.max(ax, keepdims=True)).sum(ax))
def em(Y, J, rng, starts):
    E = Y * D1 + (1 - Y) * D0                                     # log-lik gain of "present" per cell x SNV
    if J == 1:
        a = E.sum(1); p = .5
        for _ in range(60): q = 1 / (1 + np.exp(-np.clip(a + np.log(p / (1 - p)), -700, 700))); p = np.clip(q.mean(), 1e-3, 1 - 1e-3)
        return np.logaddexp(np.log(1 - p), np.log(p) + a).sum(), p
    best = -np.inf; keep = None; rate = Y.mean(0); n = Y.shape[1]
    for t in range(starts):
        if t < 4: r = (rate < np.quantile(rate, [.03, .1, .25, .5][t])).astype(float)
        else:                                                      # seed from one cell's missing SNVs
            on = np.where(Y.mean(1) > .25 * s)[0]
            if len(on) < 2: break
            r = np.clip(1 - Y[rng.choice(on, min(3, len(on)), replace=False)].mean(0), .05, .95)
        S_ = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float); ps = np.full(4, .25); pv = .3; prev = -np.inf
        for _ in range(60):
            # cell states given soft SNV groups (variational), then SNV groups given cells
            a = np.log(ps) + (E @ (1 - r))[:, None] * S_[:, 0] + (E @ r)[:, None] * S_[:, 1]; Q = np.exp(a - lse(a, 1)[:, None]); ps = np.clip(Q.mean(0), 1e-4, None); ps /= ps.sum()
            u, v = E.T @ (Q @ S_[:, 0]), E.T @ (Q @ S_[:, 1]); d = np.log(pv / (1 - pv)) + v - u; r = 1 / (1 + np.exp(-np.clip(d, -700, 700))); pv = np.clip(r.mean(), 2 / n, 1 - 2 / n)
            F = (Q * (np.log(ps) - np.log(np.maximum(Q, 1e-300)))).sum() + ((1 - r) * (u + np.log(1 - pv)) + r * (v + np.log(pv)) - r * np.log(np.maximum(r, 1e-300)) - (1 - r) * np.log(np.maximum(1 - r, 1e-300))).sum()
            if F - prev < 1e-4: break
            prev = F
        if min(r.sum(), n - r.sum()) >= 3 and F > best: best, keep = F, r > .5
    return best, keep
add = 0; groups = []
for q in sorted(set(lab)):
    Z = Y[:, lab == q]
    if Z.shape[1] < 5: continue
    l1, p = em(Z, 1, rng, 0); b2, kp2 = em(Z, 2, rng, 12); T0 = b2 - l1; nul = []
    if T0 <= 0 or Z.shape[1] < 10: groups.append(Z); continue
    for _ in range(60 if M * Z.shape[1] < 2e5 else 60):
        on = rng.random(M) < p; y = (rng.random(Z.shape) < np.where(on[:, None], s, f)).astype(float); nul.append(em(y, 2, rng, 12)[0] - em(y, 1, rng, 0)[0])
    if T0 > max(nul): groups += [Z[:, ~kp2], Z[:, kp2]]
    else: groups.append(Z)
# v2: groups from different bulk clusters (or from SNVs the bulk put in the wrong cluster) with the same cell profile are one clone:
# merge the pair with the fewest decisively (|LLR| > 5) disagreeing cells while that number is 0
L = lambda Z: Z.sum(1) * D1 + (1 - Z).sum(1) * D0
while len(groups) > 1:
    a = [L(g) for g in groups]; c = [(int(((np.abs(a[i]) > 5) & (np.abs(a[j]) > 5) & ((a[i] > 0) != (a[j] > 0))).sum()), i, j) for i in range(len(a)) for j in range(i)]
    m, i, j = min(c)
    if m: break
    groups[j] = np.hstack([groups[j], groups[i]]); groups.pop(i)
kt, ka, kp = open(W + '/ident.tsv').read().split('\t')[:3]; k = int(open(W + '/k_hpr1.txt').read()); kh = len(set(lab))
print(st, sd, kt, ka, kp, k, len(groups), flush=True)
