#!/usr/bin/env python3
"""mclust8q (autoexp 20261212): mclust8o + QUOTA=1 quota assignment (A1).
S (autoexp 20261211c, SURPRISES 3): EM restarts 3 -> NST (default 20) random starts + 1 nested start from the K-1
solution (keeps its centres, adds one random), so log-lik is non-decreasing in K; otherwise identical to the original.
T15 (autoexp 20261211b, outer_2 candidate B): mclust7 but subclonal clusters use m = 1, except inside the state
that was gained relative to the other state of the segment (case i: b_h > a_h; case ii: a_h > b_h; case iii: m_b <= 1 + [b_h > a_h])
-- avoids multiplicity aliasing (CCF 0.35 at m = 2 == CCF 0.7 at m = 1) seen after clonal WGD.

T9 (autoexp 20261211b): mclust4 with the verify_2 identifiability fix and WGD-aware subclonal multiplicity:
- case (iii) (SNV before the CN event): m_a >= 1, and |m_a - m_b| <= |a_h - b_h|, m_b = 0 only if b_h < a_h (a loss can
  remove the mutated copy; a gain cannot) -> no "trunk absorbs the 1-phi_s clone" loophole (m_b = 0 with b_h >= a_h).
- subclonal clusters may use m <= 2 in cases (i)/(ii) when that state has >= 2 copies on the HP (SNV before the clone's
  own WGD/gain), and (iii) with m_a, m_b <= 2.

T7 (autoexp 20261211b): segment-state-aware external clusterer (DeCiFer-type), extends mclust2.py.
Each SNV sits in a CN segment with two integer states a (tumour share 1-phi_s) and b (share phi_s) (convert4.py columns).
Its clone (cluster CCF phi) is either (i) inside the b population (phi <= phi_s; m copies of b), (ii) inside the a population
(phi <= 1-phi_s; m of a), or (iii) ancestral to the CN event (phi >= phi_s; m_a copies in a cells, m_b in b cells, m_b may be 0
if the event removed it). Expected VAF on the SNV's own HP h (normal 1 copy) or total (normal 2, when snv_hp is NA):
  p = t * [ m_a * (phi - phi_s) + m_b * phi_s ]  /  ( t * (a_h (1 - phi_s) + b_h phi_s) + (1 - t) nn )      (case iii)
  p = t * phi * m / D                                                                                   (cases i, ii)
With phi_s = 0 this is mclust2 (m in 1..c). Configurations are summed out with a uniform prior; as in mclust2 only the top-CCF
cluster may use m > 1 (subclonal clusters: m = 1, m_b in {0, 1}). K = 1..KMAX by BIC, 3 starts, CCF grid 0.01..1.
usage: mclust4.py data_hp.tsv out_clusters.tsv [KMAX]"""
import csv, sys, math
import numpy as np
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
KMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 6
import os
if os.environ.get('FIXK'): KMAX = max(KMAX, int(os.environ['FIXK']))
GRID = np.linspace(0.01, 1.0, 100); TOL = 0.02
cfgs, X, Dp, use = [], [], [], []
for r in rows:
    t = float(r['tumour_content']); ps = float(r['seg_phi'])
    if r['snv_hp'] in ('HP1', 'HP2'):
        h = r['snv_hp'][-1]; x = int(r['alt_hp' + h]); d = x + int(r['ref_hp' + h])
        a, b, nn = int(r['seg_a' + h]), int(r['seg_b' + h]), 1
    else:
        x = int(r['alt_counts']); d = x + int(r['ref_counts'])
        a, b, nn = int(r['seg_a1']) + int(r['seg_a2']), int(r['seg_b1']) + int(r['seg_b2']), 2
    D = t * (a * (1 - ps) + b * ps) + (1 - t) * nn
    c = []  # (alpha, beta, lo, hi, sub_ok): p = (alpha + beta * phi) / D on [lo, hi]
    if ps < 1e-6:
        c += [(0.0, t * m, 0.0, 1.0, m == 1) for m in range(1, a + 1)]
    else:
        c += [(0.0, t * m, 0.0, ps, m <= 1 + (b > a)) for m in range(1, b + 1)]           # (i)
        c += [(0.0, t * m, 0.0, 1 - ps, m <= 1 + (a > b)) for m in range(1, a + 1)]       # (ii)
        c += [(t * ps * (mb - ma), t * ma, ps, 1.0, ma == 1 and mb <= 1 + (b > a))         # (iii)
              for ma in range(1, a + 1) for mb in range(0, b + 1)
              if abs(ma - mb) <= abs(a - b) and (mb > 0 or b < a)]
    ok = d > 0 and D > 0 and len(c) > 0
    cfgs.append([(al / D, be / D, lo, hi, so) for al, be, lo, hi, so in c] if ok else [])
    X.append(x); Dp.append(d); use.append(ok)
use = np.array(use); X = np.array(X)[use]; N = np.array(Dp)[use]; C = [c for c, u in zip(cfgs, use) if u]
n = len(C); J = max(len(c) for c in C)
AL = np.zeros((n, J)); BE = np.zeros((n, J)); LO = np.ones((n, J)) * 2; HI = np.zeros((n, J)); SO = np.zeros((n, J), bool)
V = np.zeros((n, J), bool)
for i, c in enumerate(C):
    for j, (al, be, lo, hi, so) in enumerate(c):
        AL[i, j], BE[i, j], LO[i, j], HI[i, j], SO[i, j], V[i, j] = al, be, lo, hi, so, True
lg = np.vectorize(math.lgamma)
LC = lg(N + 1) - lg(X + 1) - lg(N - X + 1)
P = np.clip(AL[:, :, None] + BE[:, :, None] * GRID[None, None, :], 1e-9, 1 - 1e-6)
LG = LC[:, None, None] + X[:, None, None] * np.log(P) + (N - X)[:, None, None] * np.log1p(-P)
inr = (GRID[None, None, :] >= LO[:, :, None] - TOL) & (GRID[None, None, :] <= HI[:, :, None] + TOL) & V[:, :, None]
LG = np.where(inr, LG, -np.inf)
lpri = np.where(V, -np.log(np.maximum(V.sum(1, keepdims=True), 1)), -np.inf)
lpri_sub = np.where(V & SO, -np.log(np.maximum((V & SO).sum(1, keepdims=True), 1)), -np.inf)

def fit(K, rng, init=None):
    g = np.sort(rng.choice(len(GRID), K, replace=False)) if init is None else np.sort(init); w = np.full(K, 1.0 / K); last = -np.inf
    for _ in range(300):
        top = GRID[g].argmax()
        lp = np.empty((n, J, K))
        for k in range(K):
            pri = lpri if k == top else lpri_sub
            lp[:, :, k] = LG[:, :, g[k]] + pri + math.log(w[k])
        tot = np.logaddexp.reduce(lp.reshape(n, -1), axis=1)
        good = np.isfinite(tot); ll = tot[good].sum()
        R = np.where(good[:, None, None], np.exp(lp - np.where(good, tot, 0)[:, None, None]), 0.0)
        R = np.nan_to_num(R)
        w = np.maximum(R.sum((0, 1)) / max(good.sum(), 1), 1e-12)
        obj = np.einsum('ijk,ijg->kg', R, np.where(np.isfinite(LG), LG, -1e6))
        g = obj.argmax(1)
        if ll - last < 1e-6: break
        last = ll
    return ll, g, w, R, good

import os
if os.environ.get('ORACLE'):
    # oracle (autoexp 20261212): true K, centres at true CCF (nearest grid), weights = true SNV shares; one E-step (truepar)
    # ORACLE_EM=1: then run EM from there (ti).
    tr = list(csv.DictReader(open(os.environ['ORACLE'] + '/truth.tsv'), delimiter='\t'))
    tt = {r['clone']: float(r['true_ccf']) for r in csv.DictReader(open(os.environ['ORACLE'] + '/truth_tree.tsv'), delimiter='\t')}
    ids = set(r['mutation_id'] for r in rows); cnt = {}
    for r in tr:
        if r['mutation_id'] in ids: cnt[r['clone']] = cnt.get(r['clone'], 0) + 1
    cl = sorted(cnt, key=lambda c: -tt[c]); K = len(cl)
    g = np.array([int(np.abs(GRID - tt[c]).argmin()) for c in cl]); w = np.array([cnt[c] for c in cl], float); w /= w.sum()
    if os.environ.get('ORACLE_EM'):
        ll, g, w, R, good = fit(K, np.random.default_rng(1), g)
    else:
        top = GRID[g].argmax(); lp = np.empty((n, J, K))
        for k in range(K): lp[:, :, k] = LG[:, :, g[k]] + (lpri if k == top else lpri_sub) + math.log(w[k])
        tot = np.logaddexp.reduce(lp.reshape(n, -1), axis=1); good = np.isfinite(tot)
        R = np.nan_to_num(np.where(good[:, None, None], np.exp(lp - np.where(good, tot, 0)[:, None, None]), 0.0))
        ll = tot[good].sum()
    best = (-2 * ll + (2 * K - 1) * math.log(n), K, g, R, good); KMAX = 0
rng = np.random.default_rng(1); best = best if os.environ.get('ORACLE') else None; prev = None
for K in range(1, KMAX + 1) if not os.environ.get('ORACLE') else []:
    starts = [fit(K, rng) for _ in range(int(__import__('os').environ.get('NST', 20)))]
    if K > 1 and prev is not None:
        extra = [i for i in range(len(GRID)) if i not in set(prev.tolist())]
        starts.append(fit(K, rng, np.concatenate([prev, rng.choice(extra, 1)])))
    ll, g, w, R, good = max(starts, key=lambda f: f[0]); prev = g
    crit = os.environ.get('CRIT', 'bic'); npar = 2 * K - 1
    if crit == 'aic': bic = -2 * ll + 2 * npar
    elif crit == 'icl':
        Pz = R.sum(1)[good]; bic = -2 * ll + npar * math.log(n) - 2 * np.sum(Pz * np.log(np.clip(Pz, 1e-300, None)))
    else: bic = -2 * ll + npar * math.log(n)
    if os.environ.get('FIXK') and K != int(os.environ['FIXK']): bic = np.inf
    if best is None or bic < best[0]: best = (bic, K, g, R, good)
bic, K, g, R, good = best
order = np.argsort(-GRID[g]); rank = {k: i for i, k in enumerate(order)}
if os.environ.get('BOOT'):
    # R4 (autoexp 20261212): per-tree parametric bootstrap chooses the assignment bias aw in argmax(log lik_k + aw log w_k)
    # (idea from the fresh-restart subagent, restart/REPORT.md). Simulates from the fitted model: z ~ w, per-SNV VAF at
    # cluster k = best allowed configuration at centre g[k]; scores strict one-to-one on the simulated labels.
    Kc = len(g); top = GRID[g].argmax()
    lk = np.stack([np.logaddexp.reduce(LG[:, :, g[k]] + (lpri if k == top else lpri_sub), axis=1) for k in range(Kc)], 1)
    jb = np.stack([np.where(np.isfinite(LG[:, :, g[k]] + (lpri if k == top else lpri_sub)), LG[:, :, g[k]], -np.inf).argmax(1) for k in range(Kc)], 1)
    Pk = np.clip(np.stack([AL[np.arange(n), jb[:, k]] + BE[np.arange(n), jb[:, k]] * GRID[g[k]] for k in range(Kc)], 1), 1e-4, 1 - 1e-4)
    wk = np.maximum(R.sum((0, 1)), 1e-9); wk = wk / wk.sum(); brng = np.random.default_rng(1)
    AWS = [0, 0.25, 0.5, 0.75, 1, 1.5, 2]; sco = np.zeros(len(AWS))
    from scipy.stats import binom as _bn
    for b in range(int(os.environ['BOOT'])):
        z = brng.choice(Kc, n, p=wk); alt = brng.binomial(N, Pk[np.arange(n), z]); L2 = _bn.logpmf(alt[:, None], N[:, None], Pk)
        for j, aw in enumerate(AWS):
            lb = (L2 + aw * np.log(wk)).argmax(1); tab = np.zeros((Kc, Kc)); np.add.at(tab, (z, lb), 1)
            rw = [k for k in range(Kc) if tab[k].sum() > 0]; cl_ = [k for k in range(Kc) if tab[:, k].sum() > 0]
            tm = [tab[k].argmax() for k in rw]; cm = [tab[:, k].argmax() for k in cl_]
            sco[j] += len(rw) == len(cl_) == Kc and len(set(tm)) == len(tm) and len(set(cm)) == len(cm)
    ab = AWS[int(np.argmax(sco + 1e-3 * (np.array(AWS) == 0.5)))]
    lab_use = np.where(good, (lk + ab * np.log(wk)).argmax(1), order[0])
    print(f'boot aw={ab} sco={sco.tolist()}', file=sys.stderr)
elif os.environ.get('QUOTA'):
    # A1 (autoexp 20261212): quota assignment -- maximise sum of log posterior subject to cluster sizes = round(w_k * n_good)
    from scipy.optimize import linear_sum_assignment
    P = R.sum(1); gi = np.where(good)[0]; Kc = P.shape[1]
    wk = P[gi].sum(0) / len(gi); q = np.floor(wk * len(gi)).astype(int)
    for k in np.argsort(-(wk * len(gi) - q))[:len(gi) - q.sum()]: q[k] += 1
    cols = np.repeat(np.arange(Kc), q); cost = -np.log(np.clip(P[gi][:, cols], 1e-300, None))
    ri, ci = linear_sum_assignment(cost); lab_use = np.full(n, order[0]); lab_use[gi[ri]] = cols[ci]
else:
    lab_use = np.where(good, R.sum(1).argmax(1), order[0])
labels = np.zeros(len(rows), int); labels[use] = [rank[k] for k in lab_use]
with open(sys.argv[2], 'w') as f:
    f.write('mutation_id\tsample_id\tcluster_id\n')
    for r, l in zip(rows, labels): f.write(f"{r['mutation_id']}\t{r['sample_id']}\t{l}\n")
print(f'K {K} phi {np.round(GRID[g][order], 3).tolist()} n {n} J {J} crit {bic:.2f}', file=sys.stderr)
