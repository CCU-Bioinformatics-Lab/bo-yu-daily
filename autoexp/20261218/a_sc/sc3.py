"""A-sc v3: clone count from bulk VAF + a few single cells, one joint likelihood over all SNVs (no bulk pre-clustering, no read pairs).
Group k = binary cell profile B_k, CCF c_k, weight. SNV log-lik = cells (detection s, false call f) + zero-truncated binomial on own-HP reads.
Top-down splitting; a new group is accepted if the log-lik gain > log C(M, d) + log(M + 1) + log(n) + 3, d = cells in which its profile differs
from the nearest other group (description length of the new profile, CCF and weight; fixed before running, not tuned).
usage: python3 sc3.py <set> <seed> <M> <s> <f> <doublet> [arm: joint|sconly]  -> set seed K_true K_any K_sep k_sc4 K"""
import sys, csv, os
import numpy as np
from scipy.special import gammaln, logsumexp
X = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; st, sd = sys.argv[1:3]; M, s, f, DB = int(sys.argv[3]), *map(float, sys.argv[4:7]); arm = sys.argv[7] if len(sys.argv) > 7 else 'joint'
W = f'{X}{st}/s{sd}'; T = lambda p: list(csv.DictReader(open(p), delimiter='\t')); rng = np.random.default_rng(int(sd) + 1000 * M + 10**7 * int(os.environ.get('SC_SEED', 0)))
# ---- simulate the cells from the truth (method below never reads it)
tc = {r['mutation_id']: r['clone'] for r in T(W + '/in/truth.tsv')}; tt = T(W + '/in/truth_tree.tsv'); pa = {r['clone']: r['parent'] for r in tt}; ccf = {r['clone']: float(r['true_ccf']) for r in tt}; ks = list(ccf)
rows = T(W + '/work/sc4/in/data_hp.tsv'); ids = [r['mutation_id'] for r in rows]
a = np.array([int(r['alt_' + r['snv_hp'].lower()]) for r in rows], float); n = a + np.array([int(r['ref_' + r['snv_hp'].lower()]) for r in rows], float)
prop = np.array([max(0, ccf[k] - sum(ccf[x] for x in ks if pa[x] == k)) for k in ks]); prop /= prop.sum()
def has(c, m):
    while c != 'root':
        if c == m: return True
        c = pa[c]
    return False
H = np.array([[has(x, y) for y in ks] for x in ks]); cell = rng.choice(len(ks), M, p=prop); H2 = H[cell] | (H[rng.choice(len(ks), M, p=prop)] & (rng.random(M) < DB)[:, None])
G = H2[:, [ks.index(tc[m]) for m in ids]]; Y = (rng.random(G.shape) < np.where(G, s, f)).astype(float).T   # SNV x cell
# ---- method
E = Y * np.log(s / f) + (1 - Y) * np.log((1 - s) / (1 - f)); base = (Y * np.log(f) + (1 - Y) * np.log(1 - f)).sum(1); N = len(a)
C = np.concatenate([np.linspace(.002, .998, 250), [.999]]); BL = a[:, None] * np.log(C) + (n - a)[:, None] * np.log1p(-C) - np.log1p(-np.exp(n[:, None] * np.log1p(-C))) if arm == 'joint' else np.zeros((N, 251))
def em(R, it=25):
    F0 = -np.inf
    for _ in range(it):
        w = np.maximum(R.mean(0), 1e-9); B = (R.T @ E) > 0; ci = (R.T @ BL).argmax(1)
        L = base[:, None] + E @ B.T + BL[:, ci] + np.log(w); F = logsumexp(L, 1).sum(); R = np.exp(L - logsumexp(L, 1, keepdims=True))
        if F - F0 < 1e-3: break
        F0 = F
    return F, R, B
def cands(R, B):
    z = R.argmax(1); K = R.shape[1]
    for k in range(K):
        i = np.where(z == k)[0]
        if len(i) < 6: continue
        Z = Y[i] - Y[i].mean(0); sp = []
        u = np.linalg.svd(Z, full_matrices=False)[0][:, :2]
        for c in range(2):
            for q in (.04, .2, .5, .8, .96): sp.append(u[:, c] > np.quantile(u[:, c], q))
        o = (E[i] @ B[k])                                         # SNVs that fit their own group's cell profile worst
        for q in (.006, .01, .02, .03, .06, .1): sp.append(o <= np.quantile(o, q))
        v = a[i] / n[i]
        for q in (.1, .5, .9): sp.append(v > np.quantile(v, q))
        for m in sp:
            if 3 <= m.sum() <= len(i) - 3: R2 = np.hstack([R, np.zeros((N, 1))]); R2[i[m], K] = R2[i[m], k]; R2[i[m], k] = 0; yield R2   # no leakage: a 2% leak from a 30x larger group flips the new profile back
F, R, B = em(np.ones((N, 1)))
while R.shape[1] < 9:
    best = None
    for R2 in cands(R, B):
        Fn, Rn, Bn = em(R2)
        if np.bincount(Rn.argmax(1), minlength=Rn.shape[1]).min() < 3: continue
        d = min(int((Bn[x] != Bn[y]).sum()) for x in range(len(Bn)) for y in range(x)); gain = Fn - F - (gammaln(M + 1) - gammaln(d + 1) - gammaln(M - d + 1)) - np.log(M + 1) - np.log(N) - 3
        if best is None or gain > best[0]: best = (gain, Fn, Rn, Bn)
    if best is None or best[0] <= 0: break
    _, F, R, B = best
kt, ka, kp = open(W + '/ident.tsv').read().split('\t')[:3]
print(st, sd, kt, ka, kp, open(W + '/k_sc4.txt').read().strip(), R.shape[1], flush=True)
