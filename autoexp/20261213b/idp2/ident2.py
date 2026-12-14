"""IDP2 VAF-only baseline = ident.py with ONE change: per-read error E_VAF = 0.01 (rule in RULE.md).
usage: OMP_NUM_THREADS=1 python3 ident2.py B SETTING > .../idp2/ident2_<SETTING>.jsonl (data idp2/<SETTING>)"""
import csv, json, sys, itertools, numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize_scalar
from scipy.special import gammaln, logsumexp
D = '/bip8_disk/boyu114/autoexp_20261213b_data/idp2/' + sys.argv[2]
B = int(sys.argv[1]) if len(sys.argv) > 1 else 499
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
clip = lambda c: np.clip(c, 1e-4, 1 - 1e-4)
E_VAF = 0.01
pr = lambda c: clip(np.asarray(c, float)) * (1 - E_VAF) + (1 - clip(np.asarray(c, float))) * E_VAF

def comp_ll(a, d, c):  # n x K log binomial (without constant)
    c = pr(c); return a[:, None] * np.log(c) + (d - a)[:, None] * np.log1p(-c)

def mix_ll(a, d, c, w):
    return logsumexp(comp_ll(a, d, c) + np.log(w), axis=1).sum()

def h0_fit(a, d, c, w, i, j):
    keep = [k for k in range(len(c)) if k not in (i, j)]
    wm = np.append(np.asarray(w)[keep], w[i] + w[j]); cr = np.asarray(c)[keep]
    lo, hi = max(1e-4, min(c[i], c[j]) - 0.1), min(1 - 1e-4, max(c[i], c[j]) + 0.1)
    f = lambda m: -mix_ll(a, d, np.append(cr, m), wm)
    r = minimize_scalar(f, bounds=(lo, hi), method='bounded', options={'xatol': 1e-5})
    m = r.x if r.fun <= min(f(lo), f(hi)) else (lo if f(lo) < f(hi) else hi)
    return -f(m), np.append(cr, m), wm

def one(s):
    W = f'{D}/s{s}'; tt = tsv(f'{W}/in/truth_tree.tsv'); tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    rows = [r for r in tsv(f'{W}/in/data_hp.tsv') if r['snv_hp'] in ('HP1', 'HP2')]
    a = np.array([int(r['alt_' + r['snv_hp'].lower()]) for r in rows]); d = np.array([int(r['ref_' + r['snv_hp'].lower()]) + int(r['alt_' + r['snv_hp'].lower()]) for r in rows])
    lab = [tc[r['mutation_id']] for r in rows]
    cl = [r['clone'] for r in tt]; cc = np.array([float(r['true_ccf']) for r in tt])
    n = np.array([sum(x == k for x in lab) for k in cl]); w = np.maximum(n, 1e-9) / n.sum()
    lab_i = np.array([cl.index(x) for x in lab])
    nsup = [int(((lab_i == k) & (a >= 2)).sum()) for k in range(len(cl))]
    rng = np.random.default_rng(s); ll1 = mix_ll(a, d, cc, w); pairs = []
    for i, j in itertools.combinations(range(len(cl)), 2):
        ll0, c0, w0 = h0_fit(a, d, cc, w, i, j); T = 2 * (ll1 - ll0); ge = 0
        for _ in range(B):
            z = rng.choice(len(c0), size=len(a), p=w0 / w0.sum()); ab = rng.binomial(d, pr(c0[z]))
            Tb = 2 * (mix_ll(ab, d, cc, w) - h0_fit(ab, d, cc, w, i, j)[0]); ge += Tb >= T
        pairs.append(dict(i=cl[i], j=cl[j], ci=cc[i], cj=cc[j], T=round(T, 2), p=(1 + ge) / (B + 1)))
    bad = {cl[k] for k in range(len(cl)) if nsup[k] < 5} | {x for q in pairs if q['p'] >= 0.05 for x in (q['i'], q['j'])}
    return dict(seed=s, K=len(cl), clones=cl, ccf=cc.tolist(), n=n.tolist(), nsup=nsup, pairs=pairs,
                r1=[cl[k] for k in range(len(cl)) if nsup[k] < 5], unident=sorted(bad), ident=int(not bad))

if __name__ == '__main__':
    with Pool(25) as P:
        for r in P.imap(one, range(2001, 2121)): print(json.dumps(r), flush=True)
