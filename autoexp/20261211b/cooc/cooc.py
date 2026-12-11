#!/usr/bin/env python3
"""FC (autoexp 20261211b, second line): mutation clustering from per-SNV haplotype VAF + same-read co-occurrence of SNV pairs.

Per-SNV part = F1m2 (autoexp/20261211/mclust2.py, copied unchanged in substance): SNV i on its own HP h (snv_hp), c = cn_hp<h>
copies, purity t, cluster k with CCF phi_k, multiplicity m:
    alt_i ~ Binomial(d_i, t phi_k m / (t c + 1 - t)),  m summed out; m = 1 forced for every cluster except the top-CCF one (trunk);
    m-prior categories {1, c, middle} learned by EM.
Pair part (new): pairs.tsv gives, for SNVs i, j on the same HP h with the same copy number c on h, the reads spanning both
(n11, n10, n01, n00 = alt presence at i, j). A read comes from a normal cell (1 copy of h; weight 1 - t) -> 00, or from a tumour
cell (weight t c) and one of its c copies of h chosen uniformly. With A_i = set of cells carrying i (prob phi_i), S_i = set of
mutated copies (size m_i), o = |S_i & S_j| (hypergeometric for random copy sets), P_ij = P(cell in A_i & A_j):
    p11 = w P_ij o/c
    p10 = w [P_ij (m_i - o)/c + (phi_i - P_ij) m_i/c]      (p01 symmetric),  p00 = 1 - rest,   w = t c / (t c + 1 - t)
    P_ij = phi       if i, j in the same cluster
         = min(phi_a, phi_b)  if the clusters are related (ancestor-descendant; always so when one is the trunk)
         = 0         if different lineages (allowed only when phi_a + phi_b <= 1); prior 1/2 related, 1/2 unrelated.
Each read's allele at each SNV is flipped with probability EPS (= 0.01, fixed a priori; error floor so that impossible patterns
are penalised but not -inf). Pair term (the read-dependence part only, so the marginal alt counts already used per SNV are not
counted twice):
    T_ij(a, b) = log sum_{rel, o} prior * prod_xy p'_xy^n_xy  -  sum_x n_x. log p'_i,x  -  sum_y n_.y log p'_j,y
with m_i, m_j fixed to the per-SNV MAP multiplicity given the cluster. Pairs whose two SNVs differ in copy number on h, or whose
own HP is not h, are dropped (no copy-level information).
Inference: mean-field EM. q(z_i = k, m_i) proportional to w_k p(m|k) p(alt_i | k, m) exp(sum_{j in N(i)} sum_b q_j(b) T_ij(k, b));
phi_k updated on a 0.01 grid from the per-SNV part only. Objective = mean-field lower bound (per-SNV mixture ELBO + expected pair
terms); K = 1..6 by BIC with mclust2's penalty; for each K, 3 random starts (VAF-only EM, then pair EM) and the best bound kept.
Optional input corruption (stress test): --flip f flips each pair read's alt state at each SNV with prob f (seeded), before fitting.
usage: cooc.py <in_dir> <out_clusters.tsv> [--flip f] [--kmax 6] [--nopairs]"""
import csv, sys, math, argparse
import numpy as np
from math import comb

ap = argparse.ArgumentParser()
ap.add_argument('indir'); ap.add_argument('out')
ap.add_argument('--flip', type=float, default=0.0); ap.add_argument('--kmax', type=int, default=6)
ap.add_argument('--nopairs', action='store_true')
A = ap.parse_args()
EPS = 0.01
PI_REL = 0.5

rows = list(csv.DictReader(open(f'{A.indir}/data_hp.tsv'), delimiter='\t'))
GRID = np.linspace(0.01, 1.0, 100)
idx = {r['mutation_id']: i for i, r in enumerate(rows)}
alt, dep, cop, tt, nn, use, hp = [], [], [], [], [], [], []
for r in rows:
    t = float(r['tumour_content'])
    if r['snv_hp'] in ('HP1', 'HP2'):
        h = r['snv_hp'][-1]; a = int(r['alt_hp' + h]); d = a + int(r['ref_hp' + h]); c = int(r['cn_hp' + h]); n0 = 1
    else:
        h = None; a = int(r['alt_counts']); d = a + int(r['ref_counts']); c = int(r['major_cn']) + int(r['minor_cn']); n0 = 2
    alt.append(a); dep.append(d); cop.append(max(c, 1)); tt.append(t); nn.append(n0); use.append(c > 0 and d > 0); hp.append(h)
alt, dep, cop, tt, nn, use = map(np.array, (alt, dep, cop, tt, nn, use))
CM = int(cop[use].max()); ms = np.arange(1, CM + 1)
scale = tt[:, None] * ms[None, :] / (tt[:, None] * cop[:, None] + (1 - tt[:, None]) * nn[:, None])
valid = ms[None, :] <= cop[:, None]
lgam = np.vectorize(math.lgamma)
lchoose = lgam(dep + 1) - lgam(alt + 1) - lgam(dep - alt + 1)
cat = np.where(ms[None, :] == 1, 0, np.where(ms[None, :] == cop[:, None], 1, 2))
ui = np.where(use)[0]; pos = {g: k for k, g in enumerate(ui)}
X, D, LC = alt[use], dep[use], lchoose[use]
S, V, CAT, Cn = scale[use], valid[use], cat[use], cop[use]
N = len(X)
p = np.clip(S[:, :, None] * GRID[None, None, :], 1e-9, 1 - 1e-6)
LG = LC[:, None, None] + X[:, None, None] * np.log(p) + (D - X)[:, None, None] * np.log1p(-p)  # n x M x G

# ---- pairs
PI, PJ, PC, PT, PN = [], [], [], [], []
rng_flip = np.random.default_rng(12345)
npairs_raw = 0
try:
    prs = list(csv.DictReader(open(f'{A.indir}/pairs.tsv'), delimiter='\t'))
except FileNotFoundError:
    prs = []
for q in prs:
    npairs_raw += 1
    i, j = idx.get(q['mutation_i']), idx.get(q['mutation_j'])
    if i is None or j is None or not (use[i] and use[j]): continue
    h = q['hap'][-1]
    if hp[i] != h or hp[j] != h: continue
    ci, cj = int(rows[i]['cn_hp' + h]), int(rows[j]['cn_hp' + h])
    if ci != cj or ci < 1: continue
    n = np.array([int(q['n11']), int(q['n10']), int(q['n01']), int(q['n00'])])
    if A.flip > 0:  # input corruption: each read's alt state at each SNV flipped with prob f
        reads = np.repeat(np.array([[1, 1], [1, 0], [0, 1], [0, 0]]), n, axis=0)
        reads ^= (rng_flip.random(reads.shape) < A.flip).astype(int)
        n = np.array([np.sum((reads[:, 0] == x) & (reads[:, 1] == y)) for x, y in ((1, 1), (1, 0), (0, 1), (0, 0))])
    if n.sum() == 0: continue
    PI.append(pos[i]); PJ.append(pos[j]); PC.append(ci); PT.append(tt[i]); PN.append(n)
if A.nopairs: PI = []
PI, PJ, PC, PT = map(np.array, (PI, PJ, PC, PT)); PN = np.array(PN).reshape(-1, 4)
NP = len(PI)


HYP = np.zeros((CM + 1, CM + 1, CM + 1, CM + 1))  # HYP[c, mi, mj, o] = hypergeometric P(overlap o)
for cc in range(1, CM + 1):
    for x in range(1, cc + 1):
        for y in range(1, cc + 1):
            for o in range(0, min(x, y) + 1):
                if y - o <= cc - x: HYP[cc, x, y, o] = comb(x, o) * comb(cc - x, y - o) / comb(cc, y)


def flip2(p11, p10, p01, p00):
    e = EPS; f = 1 - e
    return (f * f * p11 + f * e * (p10 + p01) + e * e * p00, f * e * p11 + f * f * p10 + e * e * p01 + e * f * p00,
            f * e * p11 + e * e * p10 + f * f * p01 + e * f * p00, e * e * p11 + e * f * (p10 + p01) + f * f * p00)


def tval(p, fa, fb, mi, mj, rtype):
    """Pair term for entries (pair index p, cluster CCFs fa / fb, multiplicities mi / mj, relation type rtype:
    0 same cluster, 1 related (ancestor-descendant), 2 related or different lineages with prior PI_REL)."""
    c = PC[p].astype(float); w = PT[p] * c / (PT[p] * c + 1 - PT[p])
    n11, n10, n01, n00 = PN[p].T
    qi = w * fa * mi / c; qj = w * fb * mj / c
    qi = qi * (1 - EPS) + (1 - qi) * EPS; qj = qj * (1 - EPS) + (1 - qj) * EPS
    marg = (n11 + n10) * np.log(qi) + (n01 + n00) * np.log1p(-qi) + (n11 + n01) * np.log(qj) + (n10 + n00) * np.log1p(-qj)
    terms = []
    for rel in (0, 1):  # 0: cells shared (P_ij = min phi), 1: different lineages (P_ij = 0)
        if rel == 0: pr = np.where(rtype == 2, PI_REL, 1.0); Pij = np.minimum(fa, fb)
        else: pr = np.where(rtype == 2, 1 - PI_REL, 0.0); Pij = np.zeros_like(fa)
        for o in range(0, CM + 1):
            hw = HYP[PC[p], mi, mj, o] * pr
            if not hw.any(): continue
            p11 = w * Pij * o / c
            p10 = w * (Pij * (mi - o) / c + (fa - Pij) * mi / c)
            p01 = w * (Pij * (mj - o) / c + (fb - Pij) * mj / c)
            p00 = np.clip(1 - p11 - p10 - p01, 0, 1)
            with np.errstate(invalid='ignore', divide='ignore'):
                e11, e10, e01, e00 = (np.maximum(x, 1e-300) for x in flip2(p11, p10, p01, p00))
                ll = n11 * np.log(e11) + n10 * np.log(e10) + n01 * np.log(e01) + n00 * np.log(e00)
                terms.append(np.where(hw > 0, np.log(np.maximum(hw, 1e-300)) + np.nan_to_num(ll, nan=-np.inf), -np.inf))
    return np.logaddexp.reduce(np.array(terms), axis=0) - marg


def rtypes(a, b, fa, fb, top):
    return np.where(a == b, 0, np.where((a == top) | (b == top) | (fa + fb > 1), 1, 2))


def pair_table(phi, mmap, top):
    """T[p, a, b] for every kept pair p and cluster labels a (of i), b (of j)."""
    K = len(phi)
    P, Aa, Bb = np.meshgrid(np.arange(NP), np.arange(K), np.arange(K), indexing='ij')
    P, Aa, Bb = P.ravel(), Aa.ravel(), Bb.ravel()
    fa, fb = phi[Aa], phi[Bb]
    T = tval(P, fa, fb, mmap[PI[P], Aa], mmap[PJ[P], Bb], rtypes(Aa, Bb, fa, fb, top))
    return T.reshape(NP, K, K)


def pair_obj_k(k, cand, phi, mmap, top, q):
    """Expected pair term sum_p sum_ab q_ia q_jb T_p(a, b) for phi_k set to each candidate value (only entries touching k)."""
    K = len(phi); G = len(cand)
    sel = np.where((q[PI, k] > 1e-4) | (q[PJ, k] > 1e-4))[0]
    out = np.zeros(G)
    if len(sel) == 0: return out
    Pp, Bb, Gg, side = np.meshgrid(sel, np.arange(K), np.arange(G), np.arange(2), indexing='ij')
    Pp, Bb, Gg, side = Pp.ravel(), Bb.ravel(), Gg.ravel(), side.ravel()
    keep = ~((side == 1) & (Bb == k))  # (k, k) counted once
    Pp, Bb, Gg, side = Pp[keep], Bb[keep], Gg[keep], side[keep]
    a = np.where(side == 0, k, Bb); b = np.where(side == 0, Bb, k)
    ph = np.broadcast_to(phi, (len(Pp), K)).copy(); ph[np.arange(len(Pp)), k] = cand[Gg]
    fa, fb = ph[np.arange(len(Pp)), a], ph[np.arange(len(Pp)), b]
    t = tval(Pp, fa, fb, mmap[PI[Pp], a], mmap[PJ[Pp], b], rtypes(a, b, fa, fb, top))
    wq = q[PI[Pp], a] * q[PJ[Pp], b]
    np.add.at(out, Gg, wq * t)
    return out


def fit(K, rng):
    g = np.sort(rng.choice(len(GRID), K, replace=False))
    w = np.full(K, 1.0 / K); pc = np.array([0.45, 0.45, 0.10])
    q = None; last = -np.inf; usep = False
    it = 0
    while True:
        it += 1
        if not usep and it > 300 and NP:
            usep = True; last = -np.inf; it = 0
            q = q * np.exp(0.3 * rng.standard_normal(q.shape)); q /= q.sum(1, keepdims=True)
        elif it > 300: break
        pm = np.where(V, pc[CAT], 0.0); pm = pm / pm.sum(1, keepdims=True)
        top = GRID[g].argmax(); sub = np.ones(K, bool); sub[top] = False
        lp = LG[:, :, g] + np.log(np.where(V, pm, 1e-300))[:, :, None] + np.log(w)[None, None, :]
        lp = np.where(V[:, :, None], lp, -np.inf)
        lp[:, 1:, sub] = -np.inf
        lp[:, 0, sub] = (LG[:, 0, :][:, g] + np.log(w)[None, :])[:, sub]
        # MAP multiplicity per (SNV, cluster)
        mmap = (np.argmax(lp, axis=1) + 1)
        T = pair_table(GRID[g], mmap, top) if (usep and NP) else None
        if T is not None:
            # mean-field field on i from j and on j from i
            F = np.zeros((N, K))
            np.add.at(F, PI, np.einsum('pab,pb->pa', T, q[PJ]))
            np.add.at(F, PJ, np.einsum('pab,pa->pb', T, q[PI]))
            lpp = lp + F[:, None, :]
        else:
            lpp = lp
        tot = np.logaddexp.reduce(lpp.reshape(N, -1), axis=1)
        R = np.exp(lpp - tot[:, None, None])
        qn = R.sum(1)
        if T is not None:
            # damped update to avoid oscillation of the coupled mean field
            qn = 0.5 * qn + 0.5 * q; R = R / np.maximum(R.sum(1, keepdims=True), 1e-300) * qn[:, None, :]
        q = qn
        # bound: E_q[log p(x, z, m)] + H(q) + E_q[T]
        with np.errstate(invalid='ignore', divide='ignore'):
            ent = np.where(R > 0, R * (np.where(np.isfinite(lp), lp, 0) - np.log(np.where(R > 0, R, 1))), 0).sum()
        bound = ent + (np.einsum('pab,pa,pb->', T, q[PI], q[PJ]) if T is not None else 0.0)
        w = np.maximum(q.sum(0) / N, 1e-12)
        obj = np.einsum('imk,img->kg', R, np.where(V[:, :, None], LG, 0.0))
        if T is None:
            g = obj.argmax(1)
        else:
            for k in range(K):
                lo, hi = max(g[k] - 10, 0), min(g[k] + 11, len(GRID))
                cand = np.arange(lo, hi)
                g[k] = cand[np.argmax(obj[k, cand] + pair_obj_k(k, GRID[cand], GRID[g], mmap, top, q))]
        multi = Cn >= 2
        if multi.any():
            rcm = np.array([((R.sum(2) * (CAT == j) * V)[multi]).sum() for j in range(3)])
            pc = np.maximum(rcm / rcm.sum(), 1e-3)
        if abs(bound - last) < 1e-6:
            if not usep and NP:  # VAF-only EM converged -> switch the pairs on; jitter q to break ties between equal clusters
                usep = True; last = -np.inf; it = 0
                q = q * np.exp(0.3 * rng.standard_normal(q.shape)); q /= q.sum(1, keepdims=True)
                continue
            break
        last = bound
    return bound, g, w, pc, q


rng = np.random.default_rng(1)
best = None
for K in range(1, A.kmax + 1):
    fits = [fit(K, rng) for _ in range(3)]
    ll, g, w, pc, q = max(fits, key=lambda f: f[0])
    bic = -2 * ll + (2 * K - 1 + 2) * math.log(N)
    print(f'K {K} bound {ll:.1f} bic {bic:.1f} phi {np.round(np.sort(GRID[g])[::-1], 2).tolist()}', file=sys.stderr)
    if best is None or bic < best[0]:
        best = (bic, K, g, w, pc, q)
bic, K, g, w, pc, q = best
lab = q.argmax(1)
order = np.argsort(-GRID[g]); rank = {k: i for i, k in enumerate(order)}
labels = np.zeros(len(rows), int); labels[use] = [rank[k] for k in lab]
with open(A.out, 'w') as f:
    f.write('mutation_id\tsample_id\tcluster_id\n')
    for r, l in zip(rows, labels):
        f.write(f"{r['mutation_id']}\t{r['sample_id']}\t{l}\n")
print(f'pairs raw {npairs_raw} kept {NP} | K {K} phi {np.round(GRID[g][order], 3).tolist()} m-prior {np.round(pc, 2).tolist()}', file=sys.stderr)
