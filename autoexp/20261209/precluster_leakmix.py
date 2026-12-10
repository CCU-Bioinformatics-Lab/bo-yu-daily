"""Attempt 25: binomial clusters with expected haplotype VAF c (1 - eps) plus a fixed-weight uniform outlier
component (U(0,1), zero-truncated); no within-cluster rho. K by forward bootstrap LRT with null data from
the same model. Usage: python3 precluster_leakmix.py data_hp.tsv out.tsv [--eps 0.023] [--pi 0.02] [--B 40]"""
import argparse, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import precluster_jointrho as J

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('out')
    ap.add_argument('--eps', type=float, default=0.023); ap.add_argument('--pi', type=float, default=0.02)
    ap.add_argument('--B', type=int, default=40); ap.add_argument('--alpha', type=float, default=0.05)
    ap.add_argument('--kmax', type=int, default=8); ap.add_argument('--seed', type=int, default=0)
    o = ap.parse_args(); rng = np.random.default_rng(o.seed)
    ids, a, d, fm, cn, z = J.load(o.inp); fa, fd = a[fm], d[fm]
    J.P = np.concatenate([np.linspace(0.0025, 0.9975, 399), [0.999]]) * (1 - o.eps)  # grid of expected hVAF
    def lout(aa):  # zero-truncated beta-binomial(1,1) = uniform p
        return -np.log(fd + 1.0) - np.log(1 - 1 / (fd + 1.0))
    def em(L, Lo, k, st, iters=100):
        best = None
        for s0 in st:
            g = np.array(sorted(np.searchsorted(J.P, np.clip(np.array(s0) * (1 - o.eps), J.P[0], J.P[-1])))); w = np.full(k, 1 / k)
            for _ in range(iters):
                lw = np.concatenate([L[:, g] + np.log((1 - o.pi) * w + 1e-300), (Lo + np.log(o.pi))[:, None]], 1)
                m = lw.max(1, keepdims=True); r = np.exp(lw - m); tot = r.sum(1, keepdims=True); r /= tot
                ll = float((np.log(tot[:, 0]) + m[:, 0]).sum()); rc = r[:, :k]; w = rc.sum(0) / rc.sum()
                g2 = np.argmax(rc.T @ L, 1)
                if np.array_equal(g2, g): break
                g = g2
            if best is None or ll > best[0]: best = (ll, J.P[g], w.copy())
        return best
    def fit(aa, k):
        L = J.logpmf(aa, fd, 0.0); return em(L, lout(aa), k, J.starts(aa, fd, k, rng))
    def sim(rates, w):
        out = np.zeros(len(fd), int)
        for i in range(len(fd)):
            while out[i] == 0:
                p = rng.uniform() if rng.uniform() < o.pi else rates[rng.choice(len(rates), p=w / w.sum())]
                out[i] = rng.binomial(int(fd[i]), p)
        return out
    cur = fit(fa, 1); k = 1
    while k < o.kmax:
        nxt = fit(fa, k + 1); stat = 2 * (nxt[0] - cur[0]); null = []
        for _ in range(o.B):
            sa = sim(cur[1], cur[2]); null.append(2 * (fit(sa, k + 1)[0] - fit(sa, k)[0]))
        if stat <= np.quantile(null, 1 - o.alpha): break
        cur, k = nxt, k + 1
    ll, rates, w = cur
    lab = []
    for x, n in zip(a, d):
        if n == 0: lab.append(int(np.argmin(rates))); continue
        p = np.clip(rates, 1e-4, 1 - 1e-4); lab.append(int(np.argmax(np.log(w + 1e-300) + x * np.log(p) + (n - x) * np.log1p(-p))))
    order = np.argsort(-rates); rank = {int(c): i for i, c in enumerate(order)}
    with open(o.out, 'w') as fh:
        fh.write('mutation_id\tsample_id\tcluster_id\n')
        for (mid, sid), c in zip(ids, lab): fh.write(f'{mid}\t{sid}\t{rank[c]}\n')
    print(f'K {k} rates(hVAF) {[round(float(x), 3) for x in rates[order]]} eps {o.eps} pi {o.pi}')

if __name__ == '__main__':
    main()
