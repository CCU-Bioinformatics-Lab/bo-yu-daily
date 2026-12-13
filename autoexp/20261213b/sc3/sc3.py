"""SC3 = scratch (frozen scratch_method.py, md5 741c4cf4) with K chosen by a sequential parametric-bootstrap LR test
instead of BIC. K = 1, 2, ...: move to K+1 while 2*(ll_{K+1} - ll_K) is significant at ALPHA against B bootstrap
replicates drawn from the fitted K model; KMAX = 7. Everything else (trunk pinned at ccf 1, zero-truncated binomial on the
carrying HP, tree enumeration with sum-rule-constrained SNV log-lik + pair multinomial log-lik, tie -> fewer chain edges,
5-round ICM) is imported from / identical to scratch_method.py.
Zero truncation: inputs only hold SNVs with alt >= 1 on the carrying HP, and the model is a mixture of zero-truncated
binomials. Bootstrap replicates are drawn from exactly that model: component z ~ w, alt ~ Binomial(n_i, p(ccf_z)) | alt >= 1,
with the observed per-SNV depths n_i. Observed and replicate data are fitted by the same EM routine.
EM starts for K: quantile + 7 random (as scratch) + splits (+-0.02, +-0.05) of each component of the K-1 fit (trunk split: new comp
at 1-d); bootstrap replicates additionally start the K fit at the generating parameters. Deterministic (fixed seeds).
usage: python3 sc3.py <W>   (writes W/sc3_map.tsv, W/sc3_map.nwk; prints K path and p-values)"""
import sys, itertools
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/scratch')
from scratch_method import load, ll_mat, pair_ll, trees, pr  # frozen code, imported unchanged

ALPHA, B, KMAX, NRAND, SEED = 0.05, 99, 7, 7, 20261213
G = np.linspace(0.001, 0.999, 999)


class Dat:
    """Precomputed per-dataset tables. Column j < 999 = grid ccf G[j], column 999 = trunk (ccf 1)."""
    def __init__(self, a, n):
        self.a, self.n = a, n
        CG = np.concatenate([G, [1.0]]); self.CG = CG
        self.LF = ll_mat(a, n, CG)                                  # (N, 1000) full SNV log-lik
        nu, self.inv = np.unique(n, return_inverse=True)
        p = pr(CG)
        self.lp, self.l1p = np.log(p), np.log(1 - p)
        self.T = np.log1p(-(1 - p)[None, :] ** nu[:, None])         # (U, 1000) truncation term per depth
        self.U = len(nu)


def em_from(d, ccf0, w0, iters=300):
    """scratch EM (trunk pinned at 1, M-step = argmax over the same 999-point grid) from one start; the start ccfs are
    snapped to the grid. The grid M-step uses sufficient statistics grouped by depth (same argmax, faster)."""
    a, n = d.a, d.n
    idx = np.concatenate([[999], np.clip(np.rint((np.asarray(ccf0[1:], float) - 0.001) * 1000), 0, 998)]).astype(int)
    w = np.asarray(w0, float).copy(); w /= w.sum()
    K = len(idx); prev = -np.inf; ll = -np.inf
    for _ in range(iters):
        L = d.LF[:, idx] + np.log(np.maximum(w, 1e-300))[None, :]
        m = L.max(1, keepdims=True); tot = m[:, 0] + np.log(np.exp(L - m).sum(1)); ll = tot.sum()
        R = np.exp(L - tot[:, None])
        w = np.clip(R.mean(0), 1e-12, None); w /= w.sum()
        if K > 1:
            Rk = R[:, 1:]
            Ak = Rk.T @ a; Bk = Rk.T @ (n - a)
            Ru = np.zeros((d.U, K - 1)); np.add.at(Ru, d.inv, Rk)
            S = Ak[:, None] * d.lp[None, :999] + Bk[:, None] * d.l1p[None, :999] - Ru.T @ d.T[:, :999]
            idx[1:] = np.argmax(S, axis=1)
        if ll - prev < 1e-6: break
        prev = ll
    return ll, d.CG[idx].copy(), w


def fit(d, K, rng, base=None, gen=None):
    """best EM over starts: quantile, NRAND random, splits of the K-1 fit `base`, generating params `gen`."""
    starts = []
    if K == 1:
        starts.append((np.array([1.0]), np.array([1.0])))
    else:
        v = d.a / d.n
        qs = np.quantile(v[v < 0.999] if (v < 0.999).sum() > K else v, np.linspace(0.1, 0.9, K - 1))
        starts.append((np.concatenate([[1.0], qs]), np.full(K, 1.0 / K)))
        for _ in range(NRAND):
            starts.append((np.concatenate([[1.0], np.sort(rng.uniform(0.02, 0.98, K - 1))]), np.full(K, 1.0 / K)))
        if base is not None:
            bc, bw = base
            for j in range(K - 1):
                for dl in (0.02, 0.05):
                    c = bc.copy(); w = np.concatenate([bw, [bw[j] / 2]]); w[j] /= 2
                    if j == 0: new = 1 - dl
                    else: c[j] = min(bc[j] + dl, 0.999); new = max(bc[j] - dl, 0.001)
                    starts.append((np.concatenate([c, [new]]), w))
        if gen is not None: starts.append(gen)
    best = None
    for c0, w0 in starts:
        f = em_from(d, c0, w0)
        if best is None or f[0] > best[0]: best = f
    return best


def rtrunc_binom(n, p, rng):
    """Binomial(n, p) conditioned on >= 1, by redrawing zeros."""
    x = rng.binomial(n, p)
    z = x == 0
    while z.any():
        x[z] = rng.binomial(n[z], p[z]); z = x == 0
    return x


def boot_p(a, n, fK, fK1, K, rng):
    lr = 2 * (fK1[0] - fK[0])
    _, ccf, w = fK; ni = n.astype(int); null = []
    for _ in range(B):
        z = rng.choice(K, size=len(n), p=w)
        ab = rtrunc_binom(ni, pr(ccf[z]), rng).astype(float)
        db = Dat(ab, n)
        bK = fit(db, K, rng, gen=(ccf, w))
        bK1 = fit(db, K + 1, rng, base=(bK[1], bK[2]))
        null.append(2 * (bK1[0] - bK[0]))
    null = np.array(null)
    return lr, (1 + (null >= lr - 1e-6).sum()) / (B + 1)


def select_k(a, n):
    rng = np.random.default_rng(SEED)
    d = Dat(a, n)
    fK = fit(d, 1, rng); K = 1; path = []
    while K < KMAX:
        fK1 = fit(d, K + 1, rng, base=(fK[1], fK[2]))
        lr, p = boot_p(a, n, fK, fK1, K, rng)
        path.append((K, round(lr, 2), round(p, 3)))
        if p >= ALPHA: break
        fK, K = fK1, K + 1
    return K, fK, path


def constrained_ccf(a, n, z, ccf0, par):
    """Same objective/constraints as scratch_method.constrained_ccf, with the per-cluster log-lik computed on sufficient
    statistics (counts grouped by depth) for speed at K = 6-7."""
    K = len(ccf0); stats = []
    for k in range(K):
        m = z == k; nu, inv = np.unique(n[m], return_inverse=True)
        lc = (ll_mat(a[m], n[m], [0.5])[:, 0] - (a[m] * np.log(0.5) + (n[m] - a[m]) * np.log(0.5)
              - np.log1p(-(0.5) ** n[m]))).sum()  # combinatorial constant
        stats.append((a[m].sum(), (n[m] - a[m]).sum(), nu, np.bincount(inv, minlength=len(nu)), lc))
    def cll(k, c):
        A, Bn, nu, cnt, lc = stats[k]
        if len(nu) == 0: return 0.0
        p = pr(c); return lc + A * np.log(p) + Bn * np.log(1 - p) - (cnt * np.log1p(-(1 - p) ** nu)).sum()
    def f(c):
        cc = np.concatenate([[1.0], c]); return -sum(cll(k, cc[k]) for k in range(K))
    cons = []
    for k in range(K):
        kids = [c for c in range(1, K) if par[c] == k]
        if kids:
            cons.append({'type': 'ineq', 'fun': (lambda c, k=k, kids=kids:
                         (1.0 if k == 0 else c[k - 1]) - sum(c[x - 1] for x in kids))})
    r = minimize(f, np.clip(ccf0[1:], 0.01, 0.99), bounds=[(1e-3, 1.0)] * (K - 1), constraints=cons, method='SLSQP')
    return -r.fun, np.concatenate([[1.0], r.x])


def run(W):
    ids, a, n, pairs = load(W)
    N = len(a)
    K, (_, ccf, w), path = select_k(a, n)
    # ---- from here identical to scratch_method.run (after K selection) ----
    L = ll_mat(a, n, ccf) + np.log(w)[None, :]
    z = L.argmax(1)
    used = sorted(set(z))
    if 0 not in used: used = [0] + used
    ccf = ccf[used]; w = w[used]; z = np.array([used.index(x) for x in z]); K = len(used)
    best = None
    for par in trees(K):
        sl, cc = constrained_ccf(a, n, z, ccf, par)
        pl = pair_ll(pairs, z, cc, par)
        nchain = sum(1 for k in range(1, K) if par[k] != 0)
        key = (round(sl + pl, 6), -nchain)
        if best is None or key > best[0]: best = (key, par, cc)
    _, par, cc = best
    touched = sorted({p[0] for p in pairs} | {p[1] for p in pairs})
    lw = np.log(np.bincount(z, minlength=K) / N + 1e-12)
    for _ in range(5):
        changed = 0
        for i in touched:
            sc = []
            for k in range(K):
                z2 = z.copy(); z2[i] = k
                sub = [p for p in pairs if p[0] == i or p[1] == i]
                sc.append(ll_mat(a[i:i + 1], n[i:i + 1], [cc[k]])[0, 0] + lw[k] + pair_ll(sub, z2, cc, par))
            k = int(np.argmax(sc))
            if k != z[i]: z[i] = k; changed += 1
        if not changed: break
    with open(f'{W}/sc3_map.tsv', 'w') as f:
        f.write('mutation_id\tclone_id\tccf\n')
        for m, k in zip(ids, z): f.write(f'{m}\t{k}\t{cc[k]:.4f}\n')
    def nw(k):
        kids = [c for c in range(K) if par[c] == k]
        return (f"({','.join(nw(c) for c in kids)}){k}" if kids else str(k))
    open(f'{W}/sc3_map.nwk', 'w').write(f'({nw(0)})root;\n')
    return K, [round(x, 3) for x in cc], par, path


if __name__ == '__main__':
    import time; t = time.time()
    r = run(sys.argv[1])
    print(sys.argv[1], *r, f'{time.time() - t:.1f}s', flush=True)
