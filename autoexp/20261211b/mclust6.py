#!/usr/bin/env python3
"""T9 probe (autoexp 20261211b): mclust5 but subclonal clusters may use m = 1 or 2 (not only 1), with a shared
learned prior q2 on m = 2 for subclones (SNVs on a subclone branch before that subclone's own WGD/gain have m = 2;
updog-style shared dosage prior, outer_1/OTHER_FIELDS.md). Everything else = mclust5.

T8 (autoexp 20261211b) = verify_2 mclust2f, adopted as F1m5/F0m5: mclust2 with exact fractional per-HP mean CN (from seg_*) in the denominator, no segment states. F1m2 = F1m + subclonal multiplicity 1: only the top-CCF cluster (the trunk) may use m > 1 (SNVs that arose before a
gain are truncal; subclones arise after clonal gains/WGD, so their m = 1; standard in MutationTimeR-type timing).
Subclonal gains are ignored (rare in the grid).

Original notes:
F1m (autoexp 20261211, exploration): multiplicity-summed HP pre-clustering, outside haploclone.
Borrowed from polyploid genotyping (updog, Gerard et al. 2018 Genetics): the unknown multiplicity m of each SNV
is summed out of the likelihood under one shared prior learned from all SNVs ({m=1, m=c, middle}), instead of
fitting only SNVs whose haplotype has one copy (haploclone's pre-clustering).

Model: SNV i on its own HP h (snv_hp) with c = cn_hp<h> copies (tumour), purity t, cluster k with CCF phi_k:
  alt ~ Binomial(d, t phi_k m / (t c + (1 - t)))   d = alt + ref on HP h,  m in 1..c
SNVs without an alt read on any HP (snv_hp NA) use the total reads with total CN (normal 2) and are fitted the same.
SNVs on a 0-copy HP are dropped from the fit and assigned to the largest-CCF cluster.
EM over (k, m), phi_k updated on a grid; K = 1..KMAX (default 6) chosen by BIC; 3 starts per K; CCF grid 0.01-1 step 0.01.
usage: mclust.py data_hp.tsv out_clusters.tsv [KMAX]"""
import csv, sys, math
import numpy as np

rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
KMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 6
GRID = np.linspace(0.01, 1.0, 100)
alt, dep, cop, pur, use, copf = [], [], [], [], [], []
for r in rows:
    t = float(r['tumour_content'])
    if r['snv_hp'] in ('HP1', 'HP2'):
        h = r['snv_hp'][-1]; a = int(r['alt_hp' + h]); d = a + int(r['ref_hp' + h]); ps = float(r['seg_phi'])
        cf = int(r['seg_a' + h]) * (1 - ps) + int(r['seg_b' + h]) * ps; c = max(int(r['seg_a' + h]), int(r['seg_b' + h])); nn = 1
    else:
        a = int(r['alt_counts']); d = a + int(r['ref_counts']); ps = float(r['seg_phi'])
        cf = (int(r['seg_a1']) + int(r['seg_a2'])) * (1 - ps) + (int(r['seg_b1']) + int(r['seg_b2'])) * ps
        c = max(int(r['seg_a1']) + int(r['seg_a2']), int(r['seg_b1']) + int(r['seg_b2'])); nn = 2
    ok = c > 0 and d > 0
    alt.append(a); dep.append(d); cop.append(max(c, 1)); copf.append(max(cf, 1e-6)); pur.append((t, nn)); use.append(ok)
alt, dep, cop, copf = np.array(alt), np.array(dep), np.array(cop), np.array(copf)
use = np.array(use)
t = np.array([p[0] for p in pur]); nn = np.array([p[1] for p in pur])
CM = int(cop[use].max())
ms = np.arange(1, CM + 1)
# scale[i, m] = t m / (t c + (1 - t) nn); invalid m > c -> nan
scale = t[:, None] * ms[None, :] / (t[:, None] * copf[:, None] + (1 - t[:, None]) * nn[:, None])
valid = ms[None, :] <= cop[:, None]
lgam = np.vectorize(math.lgamma)
lchoose = lgam(dep + 1) - lgam(alt + 1) - lgam(dep - alt + 1)
# m-prior category: 0 = m==1, 1 = m==c (c>=2), 2 = middle
cat = np.where(ms[None, :] == 1, 0, np.where(ms[None, :] == cop[:, None], 1, 2))
X, D, LC = alt[use], dep[use], lchoose[use]
S, V, CAT, Cn = scale[use], valid[use], cat[use], cop[use]


def loglik_grid():
    # L[i, m, g] = log Binom(x | d, min(scale * phi_g, 1 - 1e-6))
    p = np.clip(S[:, :, None] * GRID[None, None, :], 1e-9, 1 - 1e-6)
    return LC[:, None, None] + X[:, None, None] * np.log(p) + (D - X)[:, None, None] * np.log1p(-p)


LG = loglik_grid()  # n x M x G


def fit(K, rng):
    g = np.sort(rng.choice(len(GRID), K, replace=False))
    w = np.full(K, 1.0 / K)
    pc = np.array([0.45, 0.45, 0.10]); q2 = 0.1
    last = -np.inf
    for _ in range(300):
        # m prior per SNV: category weights renormalised over the valid m of that SNV
        pm = np.where(V, pc[CAT], 0.0)
        pm = pm / pm.sum(1, keepdims=True)
        lp = LG[:, :, g] + np.log(np.where(V, pm, 1e-300))[:, :, None] + np.log(w)[None, None, :]
        lp = np.where(V[:, :, None], lp, -np.inf)
        top = GRID[g].argmax()
        sub = np.ones(K, bool); sub[top] = False
        # subclonal clusters: only m = 1 (prior mass of m = 1 restored to 1 there)
        lp[:, 2:, sub] = -np.inf
        lp[:, 0, sub] = (LG[:, 0, :][:, g] + math.log(1 - q2) + np.log(w)[None, :])[:, sub]
        if LG.shape[1] > 1:
            m2 = np.where(V[:, 1][:, None], LG[:, 1, :][:, g] + math.log(q2) + np.log(w)[None, :], -np.inf)
            lp[:, 1, sub] = m2[:, sub]
        tot = np.logaddexp.reduce(lp.reshape(len(X), -1), axis=1)
        ll = tot.sum()
        R = np.exp(lp - tot[:, None, None])  # n x M x K
        rk = R.sum(1)
        w = np.maximum(rk.sum(0) / len(X), 1e-12)
        # phi_k on the grid: maximise sum_i,m R[i,m,k] LG[i,m,grid]
        obj = np.einsum('imk,img->kg', R, np.where(V[:, :, None], LG, 0.0))
        g = obj.argmax(1)
        if LG.shape[1] > 1:
            rs = R[:, :, sub].sum(2); den = rs[:, :2].sum()
            q2 = float(np.clip(rs[:, 1].sum() / den, 1e-3, 0.5)) if den > 0 else q2
        rc = np.array([(R.sum(2) * (CAT == j) * V).sum() for j in range(3)])
        multi = (Cn >= 2)
        if multi.any():
            rcm = np.array([((R.sum(2) * (CAT == j) * V)[multi]).sum() for j in range(3)])
            pc = np.maximum(rcm / rcm.sum(), 1e-3)
        if ll - last < 1e-6:
            break
        last = ll
    return ll, g, w, pc, R


rng = np.random.default_rng(1)
best = None
for K in range(1, KMAX + 1):
    fits = [fit(K, rng) for _ in range(3)]
    ll, g, w, pc, R = max(fits, key=lambda f: f[0])
    bic = -2 * ll + (2 * K - 1 + 2) * math.log(len(X))
    if best is None or bic < best[0]:
        best = (bic, K, g, w, pc, R)
bic, K, g, w, pc, R = best
lab_use = R.sum(1).argmax(1)
order = np.argsort(-GRID[g])
rank = {k: i for i, k in enumerate(order)}
labels = np.full(len(rows), rank[order[0]] if False else 0)
labels[use] = [rank[k] for k in lab_use]
with open(sys.argv[2], 'w') as f:
    f.write('mutation_id\tsample_id\tcluster_id\n')
    for r, l in zip(rows, labels):
        f.write(f"{r['mutation_id']}\t{r['sample_id']}\t{l}\n")
print(f'K {K} phi {np.round(GRID[g][order], 3).tolist()} m-prior(1,c,mid) {np.round(pc, 2).tolist()}', file=sys.stderr)
