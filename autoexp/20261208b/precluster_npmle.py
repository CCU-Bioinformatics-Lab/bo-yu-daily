"""Attempt 14: NPMLE pre-clustering (Kiefer-Wolfowitz; Vinayak et al. ICML 2019) on own-haplotype counts.
Rules fixed before results: grid 0.005..0.995 step 0.005 plus 1; zero-truncated binomial; 2000 EM steps on
the weights; clusters = runs of grid points with weight > 1e-3 whose neighbours are <= 0.01 apart; clusters
with expected SNV count < 5 merge into the nearest cluster; each SNV goes to its max-posterior cluster.
Usage: python3 precluster_npmle.py data_hp.tsv out_clusters.tsv"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / '20261208'))
import hp_precluster as h

alld = h.load(sys.argv[1])
a = np.array([x[2] for x in alld], float); d = np.array([x[3] for x in alld], float)
fit = a > 0
grid = np.append(np.round(np.arange(0.005, 0.9951, 0.005), 3), 1.0)
pg = np.clip(grid, 1e-6, 1 - 1e-6)
def loglik(a, d, trunc):
    L = a[:, None] * np.log(pg) + (d - a)[:, None] * np.log(1 - pg)
    if trunc: L -= np.log(1 - (1 - pg)[None, :] ** d[:, None])
    return L
L = loglik(a[fit], d[fit], True); M = L.max(1, keepdims=True); E = np.exp(L - M)
w = np.full(len(grid), 1 / len(grid))
for _ in range(2000):
    P = E * w; P /= P.sum(1, keepdims=True); w = P.mean(0)
on = np.where(w > 1e-3)[0]
groups = []
for i in on:
    if groups and grid[i] - grid[groups[-1][-1]] <= 0.0101: groups[-1].append(i)
    else: groups.append([i])
n = fit.sum()
def summarize(groups):
    return [(float((w[g] * grid[g]).sum() / w[g].sum()), float(w[g].sum() * n)) for g in groups]
while len(groups) > 1:
    s = summarize(groups); j = min(range(len(s)), key=lambda i: s[i][1])
    if s[j][1] >= 5: break
    k = min((i for i in range(len(s)) if i != j), key=lambda i: abs(s[i][0] - s[j][0]))
    groups[k] = sorted(groups[k] + groups[j]); groups.pop(j)
# posterior over clusters: sum of grid weights within each cluster (untruncated for assignment)
La = loglik(a, d, False); Ma = La.max(1, keepdims=True); Ea = np.exp(La - Ma) * w
post = np.stack([Ea[:, g].sum(1) for g in groups], 1)
lab = post.argmax(1)
s = summarize(groups); order = sorted(range(len(groups)), key=lambda i: -s[i][0]); mp = {j: i for i, j in enumerate(order)}
with open(sys.argv[2], 'w') as fh:
    fh.write('mutation_id\tsample_id\tcluster_id\n')
    for x, l in zip(alld, lab): fh.write(f'{x[0]}\t{x[1]}\t{mp[l]}\n')
print(f'k={len(groups)} used={len(set(lab))} rates=' + ','.join(f'{s[j][0]:.3f}' for j in order), file=sys.stderr)
