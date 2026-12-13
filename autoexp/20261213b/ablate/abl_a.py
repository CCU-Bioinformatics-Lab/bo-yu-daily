"""From-scratch cluster + tree for 1+1, purity-1 HP data (autoexp 20261213b scratch attempt).
Model: SNV i on haplotype h: alt_h ~ zero-truncated Binomial(n_h, p(ccf)), p = ccf(1-e)+(1-ccf)e (reads on the other
haplotype carry no CCF information in 1+1). Trunk component pinned at ccf = 1 (so any ref read on the carrying
haplotype is near-impossible under trunk). K chosen by BIC over EM fits. Tree: enumerate parent vectors, score =
constrained SNV log-lik (sum rule) + multinomial same-read pair log-lik from cell fractions; tie -> fewer chain edges.
Then ICM on assignments with pair terms under the chosen tree. Inputs only; truth never read.
usage: python3 scratch_method.py <W>  (writes W/abl_a_map.tsv, nwk)"""
import csv, sys, itertools
import numpy as np
from scipy.special import gammaln
from scipy.optimize import minimize

E = 1e-3
KMAX = 5
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))


def load(W):
    rows = tsv(f'{W}/in/data_hp.tsv')
    ids = [r['mutation_id'] for r in rows]
    h = [r['snv_hp'][-1] for r in rows]
    a = np.array([int(r[f'alt_hp{x}']) for r, x in zip(rows, h)], float)
    n = a + np.array([int(r[f'ref_hp{x}']) for r, x in zip(rows, h)], float)
    idx = {m: i for i, m in enumerate(ids)}
    pairs = []
    for r in tsv(f'{W}/in/pairs.tsv'):
        i, j = idx.get(r['mutation_i']), idx.get(r['mutation_j'])
        if i is None or j is None: continue
        pairs.append((i, j, int(r['n11']), int(r['n10']), int(r['n01']), int(r['n00'])))
    return ids, a, n, pairs


def pr(c): return np.clip(c, 0, 1) * (1 - E) + (1 - np.clip(c, 0, 1)) * E


def ll_mat(a, n, ccf):
    """(N,K) zero-truncated binomial log-lik."""
    p = pr(np.asarray(ccf))[None, :]
    lc = gammaln(n + 1) - gammaln(a + 1) - gammaln(n - a + 1)
    l = lc[:, None] + a[:, None] * np.log(p) + (n - a)[:, None] * np.log(1 - p)
    return l - np.log1p(-(1 - p) ** n[:, None])


def em(a, n, K, rng, iters=300):
    """Trunk pinned at 1 + K-1 free components. Returns (loglik, ccf, w)."""
    best = None
    G = np.linspace(0.001, 0.999, 999); LG = ll_mat(a, n, G)
    v = a / n
    inits = []
    if K > 1:
        qs = np.quantile(v[v < 0.999] if (v < 0.999).sum() > K else v, np.linspace(0.1, 0.9, K - 1))
        inits.append(qs)
        for _ in range(7): inits.append(np.sort(rng.uniform(0.02, 0.98, K - 1)))
    else:
        inits.append(np.array([]))
    for init in inits:
        ccf = np.concatenate([[0.999], init]); w = np.full(K, 1.0 / K); prev = -np.inf  # ABLATION a: trunk free (start 0.999)
        for _ in range(iters):
            L = ll_mat(a, n, ccf) + np.log(w)[None, :]
            m = L.max(1, keepdims=True); tot = m[:, 0] + np.log(np.exp(L - m).sum(1)); ll = tot.sum()
            R = np.exp(L - tot[:, None])
            w = np.clip(R.mean(0), 1e-12, None); w /= w.sum()
            for k in range(K):  # ABLATION a: trunk free in M-step on a fine ccf grid (exact enough, vectorised)
                ccf[k] = G[np.argmax(R[:, k] @ LG)]
            if ll - prev < 1e-6: break
            prev = ll
        if best is None or ll > best[0]: best = (ll, ccf.copy(), w.copy())
    return best


def pair_ll(pairs, z, ccf, par):
    """Multinomial log-lik of same-read patterns given assignments z, clone ccf, parent vector (root=-1)."""
    K = len(ccf)
    anc = [set() for _ in range(K)]
    for k in range(K):
        x = k
        while x != -1: anc[k].add(x); x = par[x]
    tot = 0.0
    for i, j, n11, n10, n01, n00 in pairs:
        A, B = z[i], z[j]
        if A in anc[B]: p11 = ccf[B]
        elif B in anc[A]: p11 = ccf[A]
        else: p11 = 0.0
        p = np.array([p11, ccf[A] - p11, ccf[B] - p11, 1 - ccf[A] - ccf[B] + p11])
        p = np.clip(p, 0, 1) * (1 - 4 * E) + E
        tot += n11 * np.log(p[0]) + n10 * np.log(p[1]) + n01 * np.log(p[2]) + n00 * np.log(p[3])
    return tot


def trees(K):
    """All parent vectors with clone 0 (trunk) as root."""
    for pv in itertools.product(range(K), repeat=K - 1):
        par = [-1] + list(pv)
        ok = True
        for k in range(1, K):
            x, seen = k, 0
            while x != -1 and seen <= K: x = par[x]; seen += 1
            if x != -1: ok = False; break
        if ok: yield par


def constrained_ccf(a, n, z, ccf0, par):
    """Max SNV log-lik over ccf subject to children sum <= parent, trunk = 1."""
    K = len(ccf0)
    def f(c):
        cc = np.concatenate([[1.0], c])
        return -sum(ll_mat(a[z == k], n[z == k], [cc[k]])[:, 0].sum() for k in range(K))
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
    rng = np.random.default_rng(0)
    N = len(a); fits = {}
    for K in range(1, KMAX + 1):
        ll, ccf, w = em(a, n, K, rng)
        fits[K] = (ll - 0.5 * (2 * K - 1) * np.log(N), ll, ccf, w)
    K = max(fits, key=lambda k: fits[k][0]); _, _, ccf, w = fits[K]
    o = np.argsort(-ccf); ccf = ccf[o]; w = w[o]  # ABLATION a: highest-ccf component = trunk
    L = ll_mat(a, n, ccf) + np.log(w)[None, :]
    z = L.argmax(1)
    # drop empty components
    used = sorted(set(z));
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
    # ICM: reassign SNVs touched by pairs using SNV + pair terms under the chosen tree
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
    with open(f'{W}/abl_a_map.tsv', 'w') as f:
        f.write('mutation_id\tclone_id\tccf\n')
        for m, k in zip(ids, z): f.write(f'{m}\t{k}\t{cc[k]:.4f}\n')
    def nw(k):
        kids = [c for c in range(K) if par[c] == k]
        return (f"({','.join(nw(c) for c in kids)}){k}" if kids else str(k))
    open(f'{W}/abl_a_map.nwk', 'w').write(f'({nw(0)})root;\n')
    return K, [round(x, 3) for x in cc], par, {k: round(v[1], 1) for k, v in fits.items()}


if __name__ == '__main__':
    print(sys.argv[1], *run(sys.argv[1]), flush=True)
