"""B1 (outer loop 1, B): caller-aware pre-clustering for the callable data (SNVs with total alt >= KMIN only).
A binomial mixture on own-HP (alt, depth) truncated at alt >= KMIN: P(x | n, r) / P(X >= KMIN | n, r). Soft EM from several starts
(quantiles + the haploclone pre-cluster rates), K = K_pre - 1 .. K_pre + 1 chosen by BIC; SNVs assigned by MAP. Unphased SNVs
(snv_hp NA; none in callable data) would use total counts at rate/2.
usage: trunc.py data_hp.tsv precluster.tsv out.tsv [KMIN=2] [--untruncated]"""
import sys, csv, math, random, collections

tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))


import numpy as np
from scipy.stats import binom
from scipy.optimize import minimize_scalar


def lt(x, n, p, kmin, trunc):
    """vectorised truncated binomial log-likelihood; x, n, p arrays"""
    p = np.clip(p, 1e-6, 1 - 1e-6); l = binom.logpmf(x, n, p)
    if trunc and kmin > 0: l = l - np.log(np.clip(binom.sf(kmin - 1, n, p), 1e-300, None))
    return l


def fit(X, Nn, F, rates, kmin, trunc, iters=200):
    K = len(rates); w = np.full(K, 1 / K); r = np.array(rates, float); ll = None
    for _ in range(iters):
        lp = np.stack([np.log(w[k]) + lt(X, Nn, F * r[k], kmin, trunc) for k in range(K)], 1)
        m = lp.max(1, keepdims=True); s = np.exp(lp - m).sum(1, keepdims=True); tot = float((m + np.log(s)).sum())
        R = np.exp(lp - m) / s; w = np.clip(R.mean(0), 1e-6, None)
        r = np.array([minimize_scalar(lambda rr: -(R[:, k] * lt(X, Nn, F * rr, kmin, trunc)).sum(), bounds=(0.001, 0.999), method='bounded').x for k in range(K)])
        if ll is not None and abs(tot - ll) < 1e-6: break
        ll = tot
    return tot, list(r), w, R


def main():
    a = sys.argv[1:]; trunc = '--untruncated' not in a; a = [x for x in a if not x.startswith('--')]
    data, pre, out = a[:3]; kmin = int(a[3]) if len(a) > 3 else 2
    names, obs = [], []
    for r in tsv(data):
        h = r['snv_hp'].lower()
        if h == 'na': names.append(r['mutation_id']); obs.append((int(r['alt_counts']), int(r['alt_counts']) + int(r['ref_counts']), 0.5))
        else: x = int(r[f'alt_{h}']); names.append(r['mutation_id']); obs.append((x, x + int(r[f'ref_{h}']), 1.0))
    pc = {r['mutation_id']: r['cluster_id'] for r in tsv(pre)}
    groups = collections.defaultdict(list)
    for m, (x, n, f) in zip(names, obs): groups[pc[m]].append(x / max(n * f, 1))
    pre_rates = sorted((sum(v) / len(v) for v in groups.values()), reverse=True)
    vafs = sorted(x / max(n * f, 1) for x, n, f in obs)
    X = np.array([o[0] for o in obs]); Nn = np.array([o[1] for o in obs]); F = np.array([o[2] for o in obs])
    best = None; rng = random.Random(1)
    for K in range(max(1, len(pre_rates) - 1), len(pre_rates) + 2):
        starts = [[vafs[int((i + 0.5) / K * (len(vafs) - 1))] for i in range(K)]]
        if K == len(pre_rates): starts.append(pre_rates)
        for _ in range(3): starts.append(sorted(rng.uniform(0.01, 1) for _ in range(K)))
        for st in starts:
            ll, r, w, R = fit(X, Nn, F, st, kmin, trunc)
            bic = -2 * ll + (2 * K - 1) * math.log(len(obs))
            if best is None or bic < best[0]: best = (bic, K, r, w, R)
    bic, K, r, w, R = best
    asg = [int(k) for k in R.argmax(1)]
    used = sorted(set(asg), key=lambda k: -r[k]); lab = {k: i for i, k in enumerate(used)}
    with open(out, 'w') as fo:
        fo.write('mutation_id\tsample_id\tcluster_id\n')
        for m, k in zip(names, asg): fo.write(f'{m}\tS1\t{lab[k]}\n')
    print('K', len(used), 'rates', [round(r[k], 3) for k in used], 'sizes', [asg.count(k) for k in used], 'pre_rates', [round(x, 3) for x in pre_rates])


if __name__ == '__main__':
    main()
