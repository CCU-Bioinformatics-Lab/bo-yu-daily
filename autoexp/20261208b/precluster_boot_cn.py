"""Attempt 47: bootstrap-LRT pre-clustering where every phased SNV is fitted with its (fractional) haplotype
copy number c: components (cluster j, multiplicity m = 1..ceil(c), uniform), expected VAF min(rate_j*m/c, .999),
zero-truncated binomial. Usage: python3 precluster_boot_cn.py data_hp.tsv out.tsv [--B 20]"""
import argparse, csv, math, sys
import numpy as np
from scipy.optimize import minimize_scalar

def load(path):
    a, d, c, names, rows = [], [], [], [], list(csv.DictReader(open(path), delimiter='\t'))
    for r in rows:
        h = r['snv_hp']
        if h not in ('HP1', 'HP2'): continue
        x = h[-1]; aa = int(r['alt_hp' + x]); dd = aa + int(r['ref_hp' + x])
        if aa == 0 or dd == 0: continue
        a.append(aa); d.append(dd); c.append(max(float(r['cn_hp' + x]), 1.0))
    return rows, np.array(a, float), np.array(d, float), np.array(c)

def comp_ll(a, d, c, rate, trunc=True):
    # returns (n, M) log-lik over m=1..Mmax with -inf where m>ceil(c)
    M = int(np.ceil(c.max())); m = np.arange(1, M + 1)[None, :]
    p = np.clip(rate * m / c[:, None], 1e-6, 0.999)
    L = a[:, None] * np.log(p) + (d - a)[:, None] * np.log(1 - p)
    if trunc: L -= np.log(1 - (1 - p) ** d[:, None])
    valid = m <= np.ceil(c)[:, None]
    nm = np.ceil(c)[:, None]
    return np.where(valid, L - np.log(nm), -np.inf)

def em(a, d, c, rates, iters=150):
    k = len(rates); rates = np.array(rates, float); w = np.full(k, 1 / k); old = -np.inf
    for _ in range(iters):
        Ls = [comp_ll(a, d, c, rates[j]) + np.log(w[j] + 1e-300) for j in range(k)]
        allL = np.concatenate([L for L in Ls], 1); mx = allL.max(1, keepdims=True)
        s = mx[:, 0] + np.log(np.exp(allL - mx).sum(1)); ll = s.sum()
        R = [np.exp(L - s[:, None]) for L in Ls]
        w = np.array([r.sum() for r in R]) / len(a)
        for j in range(k):
            Rj = R[j]
            f = lambda q: -(Rj * np.nan_to_num(comp_ll(a, d, c, q) + np.log(np.ceil(c))[:, None], neginf=0)).sum()
            rates[j] = minimize_scalar(f, bounds=(1e-3, 1.0), method='bounded', options={'xatol': 1e-4}).x
        if ll - old < 1e-6: break
        old = ll
    return ll, list(rates), list(w)

def fit(a, d, c, k, rng, prev=None, known=None):
    v = np.sort(np.minimum(a / d * c, 1.0))
    starts = [[v[int((i + .5) * len(v) / k)] for i in range(k)], sorted(rng.uniform(.01, 1, k))]
    if prev is not None and len(prev) == k - 1:
        for j in range(k - 1):
            s = list(prev); p = s.pop(j); starts.append(sorted(s + [min(p + .03, .999), max(p - .03, .001)]))
    if known is not None and len(known) == k: starts.append(list(known))
    return max((em(a, d, c, s) for s in starts), key=lambda x: x[0])

def simulate(rates, w, d, c, rng):
    j = rng.choice(len(rates), size=len(d), p=np.array(w) / sum(w))
    m = np.array([rng.integers(1, int(np.ceil(ci)) + 1) for ci in c])
    p = np.clip(np.array(rates)[j] * m / c, 1e-6, .999); a = rng.binomial(d.astype(int), p)
    while (a == 0).any(): z = a == 0; a[z] = rng.binomial(d[z].astype(int), p[z])
    return a.astype(float)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('data_hp'); ap.add_argument('out'); ap.add_argument('--B', type=int, default=20)
    o = ap.parse_args(); rng = np.random.default_rng(0)
    rows, a, d, c = load(o.data_hp)
    k, cur = 1, fit(a, d, c, 1, rng)
    while k < 8:
        nxt = fit(a, d, c, k + 1, rng, prev=cur[1]); T = 2 * (nxt[0] - cur[0]); null = []
        for _ in range(o.B):
            sa = simulate(cur[1], cur[2], d, c, rng)
            f0 = fit(sa, d, c, k, rng, known=cur[1]); f1 = fit(sa, d, c, k + 1, rng, prev=f0[1]); null.append(2 * (f1[0] - f0[0]))
        if (1 + sum(x >= T for x in null)) / (o.B + 1) >= 0.05: break
        k, cur = k + 1, nxt
    rates, w = cur[1], cur[2]
    # assign every row: phased use own HP counts + c; others by total VAF with total CN
    with open(o.out, 'w') as fh:
        fh.write('mutation_id\tsample_id\tcluster_id\n')
        order = sorted(range(k), key=lambda j: -rates[j])
        for r in rows:
            h = r['snv_hp']
            if h in ('HP1', 'HP2'):
                x = h[-1]; aa = int(r['alt_hp' + x]); dd = aa + int(r['ref_hp' + x]); cc = max(float(r['cn_hp' + x]), 1.0)
            else:
                aa = int(r['alt_counts']); dd = aa + int(r['ref_counts']); cc = max(float(r['cn_hp1']) + float(r['cn_hp2']), 2.0)
            if dd == 0: dd = 1
            ll = [np.max(comp_ll(np.array([aa], float), np.array([dd], float), np.array([cc]), rates[j], trunc=False)) + math.log(w[j] + 1e-300) for j in range(k)]
            j = int(np.argmax(ll)); fh.write(f"{r['mutation_id']}\t{r['sample_id']}\t{order.index(j)}\n")
    print(f'k={k} rates=' + ','.join(f'{rates[j]:.3f}' for j in sorted(range(k), key=lambda j: -rates[j])), file=sys.stderr)

if __name__ == '__main__': main()
