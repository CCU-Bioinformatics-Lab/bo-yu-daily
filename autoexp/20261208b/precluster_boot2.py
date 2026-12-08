"""Attempt 8: bootstrap-LRT pre-clustering with a correct zero-truncated M step and split starts.
Usage: python3 precluster_boot2.py data_hp.tsv out_clusters.tsv [--B 40] [--alpha 0.05] [--restarts 3]"""
import argparse, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / '20261208'))
import hp_precluster as h

def em(a, d, rates, iters=300):
    k = len(rates); r = np.clip(np.array(rates, float), 1e-4, 1 - 1e-6); w = np.full(k, 1 / k); old = -np.inf
    for _ in range(iters):
        q = (1 - r)[None, :] ** d[:, None]
        L = a[:, None] * np.log(r) + (d - a)[:, None] * np.log(1 - r) - np.log(1 - q) + np.log(w + 1e-300)
        m = L.max(1, keepdims=True); s = m[:, 0] + np.log(np.exp(L - m).sum(1)); ll = s.sum()
        R = np.exp(L - s[:, None]); w = R.sum(0) / len(a)
        num = (R * a[:, None]).sum(0)
        for _ in range(10):  # fixed point of the truncated-binomial score equation
            q = (1 - r)[None, :] ** d[:, None]
            den = (R * (d[:, None] / (1 - q))).sum(0)
            r = np.clip(np.where(den > 0, num / np.where(den > 0, den, 1), r), 1e-4, 1 - 1e-6)
        if ll - old < 1e-7: break
        old = ll
    q = (1 - r)[None, :] ** d[:, None]
    L = a[:, None] * np.log(r) + (d - a)[:, None] * np.log(1 - r) - np.log(1 - q) + np.log(w + 1e-300)
    m = L.max(1, keepdims=True); ll = float((m[:, 0] + np.log(np.exp(L - m).sum(1))).sum())
    return ll, list(r), list(w)

def fit(a, d, k, rng, restarts, prev=None, known=None):
    v = np.sort(a / d); u = np.unique(np.round(v, 3))
    starts = [[v[int((i + .5) * len(v) / k)] for i in range(k)], [u[int((i + .5) * len(u) / k)] for i in range(k)]]
    starts += [sorted(rng.uniform(0.01, 1.0, k)) for _ in range(restarts)]
    if known is not None and len(known) == k:
        starts.append(list(known))  # null data: the generating rates are a start
    if prev is not None and len(prev) == k - 1:
        for j in range(k - 1):
            s = list(prev); p = s.pop(j); starts.append(sorted(s + [min(p + .03, .999), max(p - .03, .001)]))
    return max((em(a, d, s) for s in starts), key=lambda x: x[0])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('data_hp'); ap.add_argument('out')
    ap.add_argument('--B', type=int, default=40); ap.add_argument('--alpha', type=float, default=0.05)
    ap.add_argument('--restarts', type=int, default=3); ap.add_argument('--kmax', type=int, default=8)
    o = ap.parse_args()
    rng = np.random.default_rng(0)
    alld = h.load(o.data_hp); data = [x for x in alld if x[2] > 0]
    a = np.array([x[2] for x in data], float); d = np.array([x[3] for x in data], float)
    k, cur, log = 1, fit(a, d, 1, rng, o.restarts), []
    while k < o.kmax:
        nxt = fit(a, d, k + 1, rng, o.restarts, cur[1])
        T = 2 * (nxt[0] - cur[0]); null = []
        for _ in range(o.B):
            comp = rng.choice(k, size=len(d), p=np.array(cur[2]) / sum(cur[2]))
            p = np.array(cur[1])[comp]; sa = rng.binomial(d.astype(int), p)
            while (sa == 0).any():
                z = sa == 0; sa[z] = rng.binomial(d[z].astype(int), p[z])
            sa = sa.astype(float)
            f0 = fit(sa, d, k, rng, 1, known=cur[1]); f1 = fit(sa, d, k + 1, rng, 1, f0[1])
            null.append(2 * (f1[0] - f0[0]))
        pv = (1 + sum(x >= T for x in null)) / (o.B + 1)
        log.append(f'K{k}->{k+1} T={T:.1f} q95={np.quantile(null, .95):.1f} p={pv:.3f}')
        if pv >= o.alpha: break
        k, cur = k + 1, nxt
    rates, w = cur[1], cur[2]
    lab = [max(range(k), key=lambda j: math.log(w[j] + 1e-300) + h.lbin(x[2], x[3], rates[j])) for x in alld]
    used = sorted(set(lab), key=lambda j: -rates[j]); mp = {j: i for i, j in enumerate(used)}
    with open(o.out, 'w') as fh:
        fh.write('mutation_id\tsample_id\tcluster_id\n')
        for x, l in zip(alld, lab): fh.write(f'{x[0]}\t{x[1]}\t{mp[l]}\n')
    print(f'k={k} used={len(used)} rates=' + ','.join(f'{rates[j]:.3f}' for j in used) + ' | ' + '; '.join(log), file=sys.stderr)

if __name__ == '__main__':
    main()
