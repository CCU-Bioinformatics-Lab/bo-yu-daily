"""SC2 (autoexp 20261213b): haploclone clusters + scratch tree stage.
Clusters come from W/<base_arm>_map.tsv (mutation_id, clone_id); haploclone's tree is ignored. Then, as in the frozen
scratch_method.py (md5 741c4cf4): SNV i on its carrying HP, alt ~ zero-truncated Binomial(n, p(ccf)); trunk = the
cluster with the highest MLE CCF, pinned at 1 and used as root; enumerate every rooted tree over the clusters; score =
sum-rule-constrained SNV log-lik (SLSQP) + multinomial same-read pair log-lik; tie -> fewer chain edges; then ICM
pair-based SNV reassignment under the chosen tree.
Differences from scratch: (1) clusters/K from haploclone instead of EM+BIC; (2) pair log-lik takes a read error rate eps
(each alt allele read independently -> ref with prob eps per SNV per read; eps 0 = scratch); (3) ICM never empties a
cluster (K is haploclone's choice); (4) pair log-lik vectorised (same values up to float summation order).
Clusters the sum rule cannot accommodate: none is ever infeasible (the chain ordered by CCF always satisfies children
sum <= parent), so every cluster is kept; a cluster whose CCF does not fit a tree is penalised through the constrained
SNV log-lik of that tree. Empty clusters (no SNV in the input) are dropped; SNVs missing from the map are assigned to
the most likely cluster. The constraint penalty of the chosen tree (unconstrained - constrained SNV log-lik) is printed.
Inputs only; truth never read.
usage: python3 sc2.py <W> <base_arm> [--eps 0.026]  (writes W/sc2_<base_arm>_map.{tsv,nwk}; suffix _e<eps> if eps > 0)"""
import csv, sys, itertools, argparse
import numpy as np
from scipy.special import gammaln
from scipy.optimize import minimize

E = 1e-3
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
G = np.linspace(0.001, 0.999, 999)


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
    P = np.array(pairs, dtype=float).reshape(-1, 6)
    return ids, a, n, P


def pr(c): return np.clip(c, 0, 1) * (1 - E) + (1 - np.clip(c, 0, 1)) * E


def ll_mat(a, n, ccf):
    """(N,K) zero-truncated binomial log-lik."""
    p = pr(np.asarray(ccf, float))[None, :]
    lc = gammaln(n + 1) - gammaln(a + 1) - gammaln(n - a + 1)
    l = lc[:, None] + a[:, None] * np.log(p) + (n - a)[:, None] * np.log(1 - p)
    return l - np.log1p(-(1 - p) ** n[:, None])


def anc_matrix(par):
    """M[x, y] = True if x is an ancestor of y (or x == y)."""
    K = len(par); M = np.zeros((K, K), bool)
    for k in range(K):
        x = k
        while x != -1: M[x, k] = True; x = par[x]
    return M


def pair_ll(P, z, ccf, par, eps=0.0, M=None):
    """Multinomial log-lik of same-read patterns (rows of P: i, j, n11, n10, n01, n00).
    True pattern probabilities from cell fractions (sibling p11 = 0, ancestor/descendant p11 = descendant ccf);
    read errors turn each alt into ref independently with prob eps."""
    if len(P) == 0: return 0.0
    if M is None: M = anc_matrix(par)
    ccf = np.asarray(ccf, float)
    A = z[P[:, 0].astype(int)]; B = z[P[:, 1].astype(int)]
    cA, cB = ccf[A], ccf[B]
    p11 = np.where(M[A, B], cB, np.where(M[B, A], cA, 0.0))
    p = np.stack([p11, cA - p11, cB - p11, 1 - cA - cB + p11], 1)
    p = np.clip(p, 0, 1)
    if eps > 0:
        s, f = 1 - eps, eps
        p = np.stack([p[:, 0] * s * s,
                      p[:, 0] * s * f + p[:, 1] * s,
                      p[:, 0] * s * f + p[:, 2] * s,
                      p[:, 0] * f * f + (p[:, 1] + p[:, 2]) * f + p[:, 3]], 1)
    p = p * (1 - 4 * E) + E
    return float((P[:, 2:] * np.log(p)).sum())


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
    if K == 1: return ll_mat(a, n, [1.0])[:, 0].sum(), np.array([1.0])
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


def run(W, arm, eps=0.0):
    ids, a, n, P = load(W)
    N = len(a)
    cl = {r['mutation_id']: r['clone_id'] for r in tsv(f'{W}/{arm}_map.tsv')}
    labs = sorted({cl[m] for m in ids if m in cl})
    zl = np.array([labs.index(cl[m]) if m in cl else -1 for m in ids])
    # per-cluster MLE ccf on the grid; trunk = highest
    mle = np.array([G[np.argmax(ll_mat(a[zl == k], n[zl == k], G).sum(0))] for k in range(len(labs))])
    order = [int(np.argmax(mle))] + [k for k in np.argsort(-mle) if k != np.argmax(mle)]
    z = np.array([order.index(x) if x >= 0 else -1 for x in zl]); ccf = np.concatenate([[1.0], mle[order[1:]]])
    K = len(ccf)
    miss = np.where(z < 0)[0]
    if len(miss):
        z[miss] = ll_mat(a[miss], n[miss], ccf).argmax(1)
    unc = sum(ll_mat(a[z == k], n[z == k], G).sum(0).max() if k else ll_mat(a[z == 0], n[z == 0], [1.0]).sum()
              for k in range(K))
    best = None
    for par in trees(K):
        sl, cc = constrained_ccf(a, n, z, ccf, par)
        pl = pair_ll(P, z, cc, par, eps)
        nchain = sum(1 for k in range(1, K) if par[k] != 0)
        key = (round(sl + pl, 6), -nchain)
        if best is None or key > best[0]: best = (key, par, cc, sl)
    _, par, cc, sl = best
    M = anc_matrix(par)
    # ICM: reassign SNVs touched by pairs using SNV + pair terms under the chosen tree; never empty a cluster
    touched = sorted({int(x) for x in P[:, 0]} | {int(x) for x in P[:, 1]}) if len(P) else []
    sub = {i: P[(P[:, 0] == i) | (P[:, 1] == i)] for i in touched}
    lw = np.log(np.bincount(z, minlength=K) / N + 1e-12)
    cnt = np.bincount(z, minlength=K); moved = 0
    for _ in range(5):
        changed = 0
        for i in touched:
            sc = []
            for k in range(K):
                z2 = z.copy(); z2[i] = k
                sc.append(ll_mat(a[i:i + 1], n[i:i + 1], [cc[k]])[0, 0] + lw[k] + pair_ll(sub[i], z2, cc, par, eps, M))
            k = int(np.argmax(sc))
            if k != z[i] and cnt[z[i]] > 1:
                cnt[z[i]] -= 1; cnt[k] += 1; z[i] = k; changed += 1
        moved += changed
        if not changed: break
    tag = f'sc2_{arm}' + (f'_e{eps:g}' if eps > 0 else '')
    with open(f'{W}/{tag}_map.tsv', 'w') as f:
        f.write('mutation_id\tclone_id\tccf\n')
        for m, k in zip(ids, z): f.write(f'{m}\t{k}\t{cc[k]:.4f}\n')
    def nw(k):
        kids = [c for c in range(K) if par[c] == k]
        return (f"({','.join(nw(c) for c in kids)}){k}" if kids else str(k))
    open(f'{W}/{tag}_map.nwk', 'w').write(f'({nw(0)})root;\n')
    return K, [round(x, 3) for x in cc], par, f'penalty {unc - sl:.2f}', f'icm_moves {moved}', f'missing {len(miss)}'


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('W'); ap.add_argument('arm'); ap.add_argument('--eps', type=float, default=0.0)
    x = ap.parse_args()
    print(x.W, x.arm, *run(x.W, x.arm, x.eps), flush=True)
