#!/usr/bin/env python3
"""T4c (autoexp 20261211c): split a merged cluster with same-read SNV pairs (long-read-only signal).
For each non-trunk cluster with >= 20 SNVs, informative within-cluster pairs (same HP):
  nest: n11 >= 1 and exactly one of n10, n01 is 0 (the SNV seen alone is the ancestor)  -> ancestor = high-CCF side
  branch: n11 == 0 and n10 >= 1 and n01 >= 1                                             -> the two SNVs on different sides
If >= MINP informative pairs: 2-component split on per-SNV CCF estimates (own-HP reads, m = 1, majority segment state:
ccf = hvaf * (t*a_h + 1 - t) / t), initialised by the anchors (nest ancestor high / descendant low), Gaussian-free
binomial 2-means (CCF grid). Accept if binomial log-lik gain + PAIRW * (anchor pairs consistent with the split)
>= 0.5 * 2 * log(n) (BIC for one extra CCF + weight). Otherwise keep the cluster.
usage: split_pairs.py data_hp.tsv pairs.tsv clusters_in.tsv clusters_out.tsv"""
import csv, sys, math, collections
import numpy as np
from scipy.stats import binom
dp, pp, ci, co = sys.argv[1:5]
MINP, PAIRW = 2, 2.0
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
R = {r['mutation_id']: r for r in tsv(dp)}
CL = tsv(ci); cl = {r['mutation_id']: r['cluster_id'] for r in CL}
t = float(next(iter(R.values()))['tumour_content'])
def obs(m):
    r = R[m]
    if r['snv_hp'] not in ('HP1', 'HP2'): return None
    h = r['snv_hp'][-1]; x = int(r['alt_hp' + h]); d = x + int(r['ref_hp' + h]); a = max(1, int(r['seg_a' + h]))
    return x, d, t / (t * a + 1 - t)          # p = ccf * k
G = np.linspace(0.01, 1.0, 100)
def ll_at(ms, c):
    s = 0.0
    for m in ms:
        o = obs(m)
        if o and o[1] > 0: s += binom.logpmf(o[0], o[1], min(0.999, c * o[2]))
    return s
def best_ccf(ms):
    v = [ll_at(ms, c) for c in G]; i = int(np.argmax(v)); return G[i], v[i]
inf = collections.defaultdict(list)
for r in tsv(pp):
    i, j = r['mutation_i'], r['mutation_j']
    if i not in cl or j not in cl or cl[i] != cl[j]: continue
    n11, n10, n01 = int(r['n11']), int(r['n10']), int(r['n01'])
    if n11 >= 1 and (n10 == 0) != (n01 == 0) and max(n10, n01) >= 1:
        hi, lo = (i, j) if n10 >= 1 else (j, i); inf[cl[i]].append(('nest', hi, lo))
    elif n11 == 0 and n10 >= 1 and n01 >= 1: inf[cl[i]].append(('br', i, j))
size = collections.Counter(cl.values())
ccf_all = {k: best_ccf([m for m in cl if cl[m] == k])[0] for k in size}
top = max(ccf_all, key=lambda k: (ccf_all[k], size[k]))
newid = max(int(k) for k in size) + 1; out = dict(cl); log = []
for k, prs in inf.items():
    if k == top or size[k] < 20 or len(prs) < MINP: continue
    ms = [m for m in cl if cl[m] == k]
    c1, l1 = best_ccf(ms)
    hi = {p[1] for p in prs if p[0] == 'nest'}; lo = {p[2] for p in prs if p[0] == 'nest'}
    est = {}
    for m in ms:
        o = obs(m)
        if o and o[1] > 0: est[m] = (o[0] / o[1]) / o[2]
    if len(est) < 10: continue
    vals = sorted(est.values()); ch, cl_ = np.quantile(vals, 0.75), np.quantile(vals, 0.25)
    for _ in range(30):
        A = [m for m in ms if (m in hi) or (m not in lo and m in est and abs(est[m] - ch) < abs(est[m] - cl_))]
        B = [m for m in ms if m not in A]
        if len(A) < 5 or len(B) < 5: break
        ch2, _ = best_ccf(A); cl2, _ = best_ccf(B)
        if abs(ch2 - ch) < 1e-9 and abs(cl2 - cl_) < 1e-9: break
        ch, cl_ = ch2, cl2
    if len(A) < 5 or len(B) < 5: continue
    gain = ll_at(A, ch) + ll_at(B, cl_) - l1
    Aset = set(A); cons = sum((p[0] == 'nest' and p[1] in Aset and p[2] not in Aset) or
                              (p[0] == 'br' and ((p[1] in Aset) != (p[2] in Aset))) for p in prs)
    score = gain + PAIRW * cons
    ok = score >= math.log(len(ms)) and cons >= MINP
    log.append(f'cluster {k} n {len(ms)} pairs {len(prs)} consistent {cons} ccf {c1:.2f} -> {ch:.2f}/{cl_:.2f} gain {gain:.1f} accept {ok}')
    if ok:
        for m in B: out[m] = str(newid)
        newid += 1
with open(co, 'w') as f:
    f.write('mutation_id\tsample_id\tcluster_id\n')
    for r in CL: f.write(f"{r['mutation_id']}\t{r['sample_id']}\t{out[r['mutation_id']]}\n")
print('\n'.join(log), file=sys.stderr)
