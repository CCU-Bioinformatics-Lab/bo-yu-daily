"""Attempt 7 (autoexp 20261209): pre-clustering where every phased SNV is fitted with its integer haplotype
copy number c. Components (cluster j, multiplicity m = 1..c) with weight w_j * pi_c(m); pi_c is learned by
EM for each c (attempt 47 of 20261208b used a uniform pi and over-split). Expected hVAF = rate_j * m / c
(capped at 0.999). Rates on a grid, so each M step is a matrix product. K by forward bootstrap LRT whose
null data draw m from the fitted pi_c. Zero-truncated (beta-)binomial with a fixed rho.
Usage: python3 precluster_mprior.py data_hp.tsv out_clusters.tsv [--rho 0] [--B 40] [--only-c1]"""
import argparse, csv
import numpy as np
from scipy.special import betaln, gammaln

P = np.concatenate([np.linspace(0.0025, 0.9975, 399), [0.999]])
CMAX = 6

def load(path):
    rows = list(csv.DictReader(open(path), delimiter='\t'))
    ids, a, d, c = [], [], [], []
    for r in rows:
        h = r['snv_hp'][-1] if r['snv_hp'] in ('HP1', 'HP2') else None
        if h:
            x, n = int(r['alt_hp' + h]), int(r['alt_hp' + h]) + int(r['ref_hp' + h])
            cc = int(round(float(r.get('cn_hp' + h, '1'))))
        else:
            x, n, cc = int(r['alt_counts']), int(r['alt_counts']) + int(r['ref_counts']), 0
        ids.append((r['mutation_id'], r['sample_id'])); a.append(x); d.append(n); c.append(cc)
    return ids, np.array(a), np.array(d), np.array(c)

def lpmf(a, d, p, rho):
    """log zero-truncated (beta-)binomial, a/d: (N,1), p: (1,G) or (N,G)."""
    lc = gammaln(d + 1) - gammaln(a + 1) - gammaln(d - a + 1)
    if rho == 0:
        l = lc + a * np.log(p) + (d - a) * np.log1p(-p); l0 = d * np.log1p(-p)
    else:
        al = p * (1 - rho) / rho; be = (1 - p) * (1 - rho) / rho
        l = lc + betaln(a + al, d - a + be) - betaln(al, be); l0 = betaln(al, d + be) - betaln(al, be)
    return l - np.log(-np.expm1(l0))

class Data:
    """Per (c, m): log-likelihood matrix over the rate grid for the SNVs with copy number c."""
    def __init__(self, a, d, c, rho):
        self.a, self.d, self.c = a, d, c
        self.cs = sorted(set(int(x) for x in c))
        self.idx = {cc: np.where(c == cc)[0] for cc in self.cs}
        self.L = {}
        for cc in self.cs:
            i = self.idx[cc]
            for m in range(1, cc + 1):
                p = np.clip(P * m / cc, 1e-4, 0.999)[None, :]
                self.L[cc, m] = lpmf(a[i, None].astype(float), d[i, None].astype(float), p, rho)

def em(D, k, start, iters=150):
    g = np.array(sorted(np.searchsorted(P, np.clip(start, P[0], P[-1]))))
    w = np.full(k, 1 / k); pi = {cc: np.full(cc, 1 / cc) for cc in D.cs}; old = -np.inf
    for _ in range(iters):
        ll = 0.0; num = np.zeros((k, len(P))); wsum = np.zeros(k); pis = {}
        for cc in D.cs:
            # log weight of (j, m) for SNVs with copy number cc: N_c x k x cc
            lw = np.stack([np.stack([D.L[cc, m][:, g[j]] for m in range(1, cc + 1)], 1) + np.log(w[j] + 1e-300)
                           for j in range(k)], 1) + np.log(pi[cc] + 1e-300)[None, None, :]
            mx = lw.max((1, 2), keepdims=True); r = np.exp(lw - mx); s = r.sum((1, 2), keepdims=True); r /= s
            ll += float((np.log(s[:, 0, 0]) + mx[:, 0, 0]).sum())
            wsum += r.sum((0, 2)); pis[cc] = r.sum((0, 1))
            for m in range(1, cc + 1):
                num += r[:, :, m - 1].T @ D.L[cc, m]
        w = wsum / wsum.sum(); pi = {cc: pis[cc] / pis[cc].sum() for cc in D.cs}
        g2 = np.argmax(num, 1)
        if np.array_equal(g2, g) and ll - old < 1e-6: break
        g, old = g2, ll
    return ll, P[g], w, pi

def fit(D, k, rng, prev=None):
    v = np.sort(np.minimum(D.a / np.maximum(D.d, 1), 0.999)); u = np.unique(np.round(v, 3))
    starts = [[v[int((i + .5) * len(v) / k)] for i in range(k)], [u[int((i + .5) * len(u) / k)] for i in range(k)],
              list(np.sort(rng.uniform(0.01, 1, k)))]
    if prev is not None:
        for j in range(len(prev)):
            s = list(prev); p = s.pop(j); starts.append(sorted(s + [min(p + .03, .999), max(p - .03, .003)]))
    return max((em(D, k, s) for s in starts), key=lambda x: x[0])

def simulate(rates, w, pi, D, rng, rho):
    a = np.zeros(len(D.a), int)
    for cc in D.cs:
        for i in D.idx[cc]:
            while a[i] == 0:
                j = rng.choice(len(rates), p=w); m = rng.choice(cc, p=pi[cc]) + 1
                p = min(rates[j] * m / cc, 0.999)
                q = rng.beta(p * (1 - rho) / rho, (1 - p) * (1 - rho) / rho) if rho > 0 else p
                a[i] = rng.binomial(int(D.d[i]), q)
    return a

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('out')
    ap.add_argument('--rho', type=float, default=0.0); ap.add_argument('--B', type=int, default=40)
    ap.add_argument('--alpha', type=float, default=0.05); ap.add_argument('--kmax', type=int, default=8)
    ap.add_argument('--seed', type=int, default=0); ap.add_argument('--only-c1', action='store_true')
    o = ap.parse_args(); rng = np.random.default_rng(o.seed)
    ids, a, d, c = load(o.inp)
    fm = (a > 0) & (d > 0) & (c >= 1) & (c <= CMAX)
    if o.only_c1: fm &= c == 1
    D = Data(a[fm], d[fm], c[fm], o.rho)
    cur = fit(D, 1, rng); k = 1
    while k < o.kmax:
        nxt = fit(D, k + 1, rng, prev=list(cur[1]))
        stat = 2 * (nxt[0] - cur[0]); null = []
        for _ in range(o.B):
            sa = simulate(cur[1], cur[2], cur[3], D, rng, o.rho)
            Ds = Data(sa, D.d, D.c, o.rho)
            f0 = fit(Ds, k, rng); f1 = fit(Ds, k + 1, rng, prev=list(f0[1]))
            null.append(2 * (f1[0] - f0[0]))
        if stat <= np.quantile(null, 1 - o.alpha): break
        cur, k = nxt, k + 1
    ll, rates, w, pi = cur
    lab = []
    for x, n, cc in zip(a, d, c):
        if n == 0: lab.append(int(np.argmin(rates))); continue
        ce = cc if 1 <= cc <= CMAX else 2
        prior = pi.get(ce, np.full(ce, 1 / ce))
        best = np.full(len(rates), -np.inf)
        for m in range(1, ce + 1):
            p = np.clip(rates * m / ce, 1e-4, 1 - 1e-4)
            best = np.logaddexp(best, np.log(prior[m - 1] + 1e-300) + x * np.log(p) + (n - x) * np.log1p(-p))
        lab.append(int(np.argmax(np.log(w + 1e-300) + best)))
    order = np.argsort(-rates); rank = {int(j): i for i, j in enumerate(order)}
    with open(o.out, 'w') as fh:
        fh.write('mutation_id\tsample_id\tcluster_id\n')
        for (mid, sid), j in zip(ids, lab): fh.write(f'{mid}\t{sid}\t{rank[j]}\n')
    print(f'K {k} rates {[round(float(x), 3) for x in rates[order]]} pi {{{", ".join(f"{cc}: {[round(float(v), 2) for v in p]}" for cc, p in pi.items())}}}')

if __name__ == '__main__':
    main()
