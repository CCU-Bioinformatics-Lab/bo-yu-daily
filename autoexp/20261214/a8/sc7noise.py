"""A8 = A5 + a learned noise component on the VAF term only (mclust-style, Banfield & Raftery 1993).
VAF lik of SNV i under cluster c: (1-PI) ZTBin(a|n,p(c)) + PI U(a|n), U = zero-truncated uniform-VAF beta-binomial = 1/n.
PI: dataset-level, ML WITHOUT labels, fixed before the K search. Rule (stated once, not tuned): VAF-only mixture
(trunk pinned + K-1 free ccfs + noise component, joint EM over ccf/w/PI) for K = 1..5; K chosen by BIC
(2K-1 params: K-1 ccfs, K-1 weights, PI); PI = that fit's PI. M-step for ccf uses signal responsibilities R*(1-gamma)
(generalised EM). Bootstrap simulate(): each SNV is an outlier with prob PI, p ~ U(0,1). Pair term unchanged.
Env A8_PI overrides the estimate (A8_PI=0 reproduces A5 byte-for-byte). Writes a8_map.tsv/.nwk."""
"""A5 = A4 (SC7 + consistent bootstrap) + A1 final labels with preserved cluster sizes (round(sum R), assignment problem)."""
"""A4 (autoexp 20261214, from outer-1 cross-domain candidate 2: calibrate the composite LR test for within-read dependence)
= SC7 (original VAF x pair composite likelihood, unchanged) with a CONSISTENT parametric bootstrap for the K test:
replicate pairs drawn first, each SNV VAF = alt among its spanning reads + Binomial(remaining depth, p) (as A3b).
"""
"""SC7 = SC4 (md5 7306d7cf) with the VAF-term error E read from env SC7_E (estimated per dataset by r3/est_e.py, no labels)."""
"""SC4 = pairs drive clustering, K choice and tree jointly (autoexp 20261213b).
Model for K clusters (cluster 0 = trunk, ccf pinned at 1), tree `par` (par[0] = -1), ccf c, weights w:
  SNV i:  alt_i ~ zero-truncated Binomial(n_i, p(c_z)), p = c(1-E) + (1-c)E (as scratch/sc3), z_i ~ w
  pair e = (s,t) with ntot_e spanning reads: (n11,n10,n01,n00) ~ Mult(ntot_e, q(z_s, z_t; c, tree, eps)) (as idp.qtensor)
Objective = exact marginal log-lik over all assignments (pair-graph components enumerated exactly, as idp.Plan).
Fit for a fixed (K, tree): EM; E-step = exact node and edge posteriors; M-step = w from node posteriors, c by
coordinate ascent on the 999-point ccf grid of (expected VAF log-lik + expected pair log-lik) inside the sum-rule
interval of each cluster. Starts: either (c, w) or hard labels z0 (M-step first, so pair-guided splits keep their labels).
K choice: K = 1, 2, ...; candidate K+1 fits = splits of every cluster j of the K fit (new cluster n as child of j or as
sibling of j, each with every subset of j's children (<= 8 subsets) moved under n; starts: ccf +-0.03 param split, VAF
median split, discordant-pair split: SNVs of j that are the 'absent' side of a within-j pair with 10/01 reads go to n),
plus, when K+1 <= 4, every tree started from the VAF-only EM fit. Candidates are screened by NSCREEN EM steps, top NKEEP
run to convergence. LR = 2(F_{K+1} - F_K) is referred to a parametric bootstrap from the fitted K model (labels, VAF with
observed depths, pair patterns with observed spanning-read counts), replicate K fit = EM from the generating params,
replicate K+1 fit = the same candidate procedure. Move to K+1 iff (1 + #{T_b >= T}) / (B + 1) <= ALPHA; bootstrap stops as
soon as that is impossible. KMAX 7. Final: K fixed, every tree (K <= 5) re-fit from the chosen fit; best F, ties (|dF| <
TIE) -> fewer chain edges; labels = argmax posterior; empty clusters removed (children reattached to parent).
Deterministic (fixed seed). Inputs only; truth never read.
usage: python3 sc4.py <W> [eps]   (writes W/sc7_map.tsv, W/sc7_map.nwk; prints K path)"""
import sys, itertools, time
import numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/scratch')
import os, scratch_method
scratch_method.E = float(os.environ['SC7_E'])  # R3: VAF-term error estimated from the data (r3/est_e.py); pair term unchanged
from scratch_method import load, ll_mat, pr, trees  # frozen, unchanged
PI = 0.0  # set in run() before the K search

E = 1e-3
ALPHA, B, KMAX, SEED = 0.05, 39, 7, 20261213
NSCREEN, NKEEP, MAXIT, TOL, TIE = 4, 4, 80, 1e-3, 1e-2
G = np.linspace(0.001, 0.999, 999); CG = np.concatenate([G, [1.0]])  # grid index 999 = trunk


def anc(par):
    K = len(par); M = np.eye(K, dtype=bool)
    for k in range(K):
        x = par[k]
        while x != -1: M[x, k] = True; x = par[x]
    return M


def qpat(cA, cB, mAB, mBA, eps):
    """pattern probs (...,4) for 11,10,01,00; mAB: A ancestor-or-equal of B."""
    cA, cB = np.broadcast_arrays(np.asarray(cA, float), np.asarray(cB, float))
    p11 = np.where(mAB, cB, np.where(mBA, cA, 0.0))
    p = np.clip(np.stack([p11, cA - p11, cB - p11, 1 - cA - cB + p11], -1), 0, 1); p = p / p.sum(-1, keepdims=True)
    if eps > 0:
        s, f = 1 - eps, eps
        p = np.stack([p[..., 0] * s * s, p[..., 0] * s * f + p[..., 1] * s, p[..., 0] * s * f + p[..., 2] * s,
                      p[..., 0] * f * f + (p[..., 1] + p[..., 2]) * f + p[..., 3]], -1)
    p = p * (1 - 4 * E) + E
    return p / p.sum(-1, keepdims=True)


def qtensor(c, M, eps):
    c = np.asarray(c, float)
    return qpat(c[:, None], c[None, :], M, M.T, eps)


class Struct:
    """pair-graph components (fixed for a dataset and its bootstrap replicates), per K enumeration tables."""
    def __init__(self, N, pi, pj):
        self.N, self.pi, self.pj = N, np.asarray(pi, int), np.asarray(pj, int); par = list(range(N))
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for s, t in zip(pi, pj): par[f(s)] = f(t)
        inpair = sorted(set(pi) | set(pj)); comps = {}
        for v in inpair: comps.setdefault(f(v), []).append(v)
        self.single = np.array(sorted(set(range(N)) - set(inpair)), int)
        self.loc = {}; self.bysize = {}
        for r, nodes in comps.items():
            for q, v in enumerate(nodes): self.loc[v] = (r, q)
            self.bysize.setdefault(len(nodes), []).append(r)
        self.comps = comps; self.cache = {}

    def tables(self, K):
        if K in self.cache: return self.cache[K]
        out = []
        for sz, roots in sorted(self.bysize.items()):
            cid = {r: x for x, r in enumerate(roots)}
            CF = np.array(list(itertools.product(range(K), repeat=sz)), int)
            Nn = np.array([self.comps[r] for r in roots], int)
            combos = {}
            for e, (s, t) in enumerate(zip(self.pi, self.pj)):
                r = self.loc[s][0]
                if r in cid: combos.setdefault((self.loc[s][1], self.loc[t][1]), []).append((e, cid[r]))
            cmb = []
            for (la, lb), v in combos.items():
                idx = CF[:, la] * K + CF[:, lb]
                cmb.append((idx, np.array([x[0] for x in v]), np.array([x[1] for x in v]), np.eye(K * K)[idx]))
            oh = [np.eye(K)[CF[:, n]] for n in range(sz)]
            out.append((Nn, CF, cmb, oh))
        self.cache[K] = out
        return out

    def estep(self, U, Psi, K):
        """exact marginal log-lik, node posteriors (N,K), edge posteriors (E,K*K)."""
        R = np.zeros_like(U); Re = np.zeros((len(self.pi), K * K))
        Us = U[self.single]; m = Us.max(1, keepdims=True); ls = np.log(np.exp(Us - m).sum(1, keepdims=True)) + m
        tot = ls.sum(); R[self.single] = np.exp(Us - ls)
        for Nn, CF, cmb, oh in self.tables(K):
            T = np.zeros((len(Nn), len(CF)))
            for n in range(Nn.shape[1]): T += U[Nn[:, n]][:, CF[:, n]]
            for idx, es, cs, _ in cmb: T[cs] += Psi[es][:, idx]
            m = T.max(1, keepdims=True); lz = np.log(np.exp(T - m).sum(1, keepdims=True)) + m
            tot += lz.sum(); P = np.exp(T - lz)
            for n in range(Nn.shape[1]): R[Nn[:, n]] = P @ oh[n]
            for idx, es, cs, ohe in cmb: Re[es] = P[cs] @ ohe
        return float(tot), R, Re


class Data:
    def __init__(self, a, n, cnt, st):
        self.a, self.n, self.cnt, self.st = a, n, cnt, st
        self.LF0 = ll_mat(a, n, CG)
        if PI > 0:
            self.lU = np.log(PI) - np.log(n)  # log(PI * U)
            self.LF = np.logaddexp(np.log1p(-PI) + self.LF0, self.lU[:, None])
        else:
            self.LF = self.LF0
        nu, self.inv = np.unique(n, return_inverse=True); self.nu = nu
        p = pr(CG); self.lp, self.l1p = np.log(p), np.log(1 - p)
        self.T = np.log1p(-(1 - p)[None, :] ** nu[:, None])
        self.ntot = cnt.sum(1)


def gidx(c):
    c = np.asarray(c, float)
    return np.where(c >= 1.0, 999, np.clip(np.rint((c - 0.001) * 1000), 0, 998)).astype(int)


def feasible(c, par):
    """scale children down so that the sum rule holds (top-down), snap to grid; trunk = 1."""
    c = np.array(c, float); c[0] = 1.0; K = len(c)
    order = sorted(range(K), key=lambda k: depth(par, k))
    for k in order:
        kids = [x for x in range(K) if par[x] == k]
        s = sum(c[x] for x in kids)
        if s > c[k] - 1e-3 * len(kids):
            for x in kids: c[x] = max(0.001, c[x] * (c[k] - 1e-3 * len(kids)) / max(s, 1e-9))
    c[1:] = np.clip(np.floor((c[1:] - 0.001) * 1000) / 1000 + 0.001, 0.001, 0.999)
    return c


def depth(par, k):
    d = 0
    while par[k] != -1: k = par[k]; d += 1
    return d


class Fit:
    __slots__ = ('F', 'c', 'w', 'par', 'R')
    def __init__(self, F, c, w, par, R): self.F, self.c, self.w, self.par, self.R = F, c, w, par, R


def unary(d, c, w):
    return d.LF[:, gidx(c)] + np.log(np.maximum(w, 1e-300))[None, :]


def sig(d, R, idx):
    """signal responsibilities R*(1-gamma), gamma = posterior of the noise component given cluster (identity if PI=0)."""
    if PI <= 0: return R
    return R * (1 - np.exp(d.lU[:, None] - d.LF[:, idx]))


def mstep(d, R, Re, c, par, eps, sweeps=2):
    K = len(c); w = np.clip(R.mean(0), 1e-12, None); w /= w.sum(); c = c.copy()
    M = anc(par)
    Wp = (Re.reshape(-1, K, K)[:, :, :, None] * d.cnt[:, None, None, :]).sum(0)  # (K,K,4)
    if K == 1: return c, w
    R = sig(d, R, gidx(c))
    Ak = R.T @ d.a; Bk = R.T @ (d.n - d.a)
    Ru = np.zeros((len(d.nu), K)); np.add.at(Ru, d.inv, R)
    SV = Ak[:, None] * d.lp[None, :999] + Bk[:, None] * d.l1p[None, :999] - Ru.T @ d.T[:, :999]  # (K,999)
    kids = [[x for x in range(K) if par[x] == k] for k in range(K)]
    for _ in range(sweeps):
        for k in range(1, K):
            lo = sum(c[x] for x in kids[k]); p = par[k]
            hi = c[p] - sum(c[x] for x in kids[p] if x != k)
            ok = (G >= lo - 1e-9) & (G <= hi + 1e-9)
            if not ok.any(): continue
            g = G[ok]; f = SV[k, ok].copy()
            others = [B for B in range(K) if B != k]
            if others:
                ob = np.array(others)
                q1 = qpat(g[:, None], c[ob][None, :], M[k, ob][None, :], M[ob, k][None, :], eps)  # (g, nb, 4)
                f += (np.log(q1) * Wp[k, ob][None]).sum((1, 2))
                q2 = qpat(c[ob][None, :], g[:, None], M[ob, k][None, :], M[k, ob][None, :], eps)
                f += (np.log(q2) * Wp[ob, k][None]).sum((1, 2))
            q3 = qpat(g, g, True, True, eps); f += (np.log(q3) * Wp[k, k][None]).sum(1)
            c[k] = g[int(np.argmax(f))]
    return c, w


def em(d, par, eps, c=None, w=None, z0=None, iters=MAXIT):
    K = len(par); st = d.st; M = anc(par)
    if z0 is not None:
        R = np.eye(K)[z0]; Re = R[st.pi][:, :, None] * R[st.pj][:, None, :]
        c0 = np.ones(K)
        for k in range(1, K):
            m = z0 == k; c0[k] = (d.a[m].sum() / max(d.n[m].sum(), 1)) if m.any() else 0.05
        c, w = mstep(d, R, Re.reshape(len(st.pi), -1), feasible(c0, par), par, eps)
    else:
        c = feasible(c, par); w = np.asarray(w, float) / np.sum(w)
    prev = -np.inf; F = -np.inf; R = None
    for it in range(iters):
        Psi = d.cnt @ np.log(qtensor(c, M, eps)).reshape(-1, 4).T
        F, R, Re = st.estep(unary(d, c, w), Psi, K)
        if F - prev < TOL: break
        prev = F
        c, w = mstep(d, R, Re, c, par, eps)
    return Fit(F, c, w, list(par), R)


def screen(d, cands, eps, nkeep=NKEEP):
    """cands: list of (par, kwargs). Short EM on each, full EM on the best nkeep."""
    if not cands: return None
    short = [(em(d, par, eps, iters=NSCREEN, **kw).F, i) for i, (par, kw) in enumerate(cands)]
    short.sort(key=lambda x: -x[0]); best = None
    for _, i in short[:nkeep]:
        par, kw = cands[i]; f = em(d, par, eps, **kw)
        if best is None or f.F > best.F: best = f
    return best


def split_cands(d, fit, eps):
    K = len(fit.par); par = fit.par; c, w = fit.c, fit.w; z = fit.R.argmax(1); st = d.st; out = []
    v = d.a / d.n
    for j in range(K):
        kids = [x for x in range(K) if par[x] == j]
        subs = [S for r in range(len(kids) + 1) for S in itertools.combinations(kids, r)][:8]
        tops = []
        for S in subs:
            p2 = list(par) + [j]
            for x in S: p2[x] = K
            tops.append(('child', p2))
            if j != 0:
                p3 = list(par) + [par[j]]
                for x in S: p3[x] = K
                tops.append(('sib', p3))
        mj = np.where(z == j)[0]
        # discordant-pair split
        gz = None
        if len(mj) >= 2:
            inj = (z[st.pi] == j) & (z[st.pj] == j)
            low = set()
            for e in np.where(inj)[0]:
                n11, n10, n01, _ = d.cnt[e]
                if n10 > 0 and n01 == 0: low.add(st.pj[e])
                elif n01 > 0 and n10 == 0: low.add(st.pi[e])
                elif n10 > 0 and n01 > 0: low.add(st.pj[e])
            if low and len(low) < len(mj):
                gz = z.copy(); gz[list(low)] = K
        mz = None
        if len(mj) >= 4 and j != 0:
            med = np.median(v[mj]); mz = z.copy(); mz[mj[v[mj] < med]] = K
        for kind, p2 in tops:
            for dl in (0.03,):
                c2 = np.append(c, 0.0); w2 = np.append(w, w[j] / 2); w2[j] /= 2
                if j == 0: c2[K] = 1 - dl
                elif kind == 'child': c2[j] = min(c[j] + dl, 0.999); c2[K] = max(c[j] - dl, 0.001)
                else: c2[j] = max(c[j] / 2 + dl, 0.001); c2[K] = max(c[j] / 2 - dl, 0.001)
                out.append((p2, dict(c=c2, w=w2)))
            if gz is not None: out.append((p2, dict(z0=gz)))
            if mz is not None: out.append((p2, dict(z0=mz)))
    return out


def vaf_em(d, K, rng):
    """VAF-only EM (trunk pinned), quantile + 3 random starts; returns (c, w)."""
    best = None; v = d.a / d.n
    starts = [np.quantile(v[v < 0.999] if (v < 0.999).sum() > K else v, np.linspace(0.1, 0.9, K - 1))]
    for _ in range(3): starts.append(np.sort(rng.uniform(0.02, 0.98, K - 1)))
    for s in starts:
        idx = np.concatenate([[999], gidx(s)]); w = np.full(K, 1.0 / K); prev = -np.inf
        for _ in range(200):
            L = d.LF[:, idx] + np.log(w)[None, :]; m = L.max(1, keepdims=True)
            tot = m[:, 0] + np.log(np.exp(L - m).sum(1)); ll = tot.sum(); R = np.exp(L - tot[:, None])
            w = np.clip(R.mean(0), 1e-12, None); w /= w.sum()
            Rk = sig(d, R, idx)[:, 1:]; Ru = np.zeros((len(d.nu), K - 1)); np.add.at(Ru, d.inv, Rk)
            S = (Rk.T @ d.a)[:, None] * d.lp[None, :999] + (Rk.T @ (d.n - d.a))[:, None] * d.l1p[None, :999] - Ru.T @ d.T[:, :999]
            idx[1:] = np.argmax(S, 1)
            if ll - prev < 1e-6: break
            prev = ll
        if best is None or ll > best[0]: best = (ll, CG[idx].copy(), w)
    return best[1], best[2]


def fit_next(d, fit, eps, rng):
    """best K+1 fit from the K fit (procedure used for observed data and every bootstrap replicate)."""
    K1 = len(fit.par) + 1
    cands = split_cands(d, fit, eps)
    if K1 <= 4:
        c, w = vaf_em(d, K1, rng)
        cands += [(par, dict(c=c, w=w)) for par in trees(K1)]
    return screen(d, cands, eps)


def simulate(d, fit, eps, rng):
    K = len(fit.par); z = rng.choice(K, size=len(d.a), p=fit.w); p = pr(fit.c[z]); ni = d.n.astype(int)
    if PI > 0:
        out = rng.random(len(d.a)) < PI; p = np.where(out, rng.uniform(0, 1, len(d.a)), p)
    Q = qtensor(fit.c, anc(fit.par), eps)
    cnt = np.array([rng.multinomial(int(t), Q[z[s], z[u]]) for t, s, u in zip(d.ntot, d.st.pi, d.st.pj)], float).reshape(-1, 4)
    sa = np.zeros(len(d.a), int); stt = np.zeros(len(d.a), int)
    if len(cnt):
        np.add.at(sa, d.st.pi, (cnt[:, 0] + cnt[:, 1]).astype(int)); np.add.at(sa, d.st.pj, (cnt[:, 0] + cnt[:, 2]).astype(int))
        np.add.at(stt, d.st.pi, cnt.sum(1).astype(int)); np.add.at(stt, d.st.pj, cnt.sum(1).astype(int))
    rest = np.maximum(ni - stt, 0); sa = np.minimum(sa, ni)
    x = sa + rng.binomial(rest, p); bad = (x == 0) & (rest > 0)
    for _ in range(50):
        if not bad.any(): break
        x[bad] = sa[bad] + rng.binomial(rest[bad], p[bad]); bad = (x == 0) & (rest > 0)
    x[x == 0] = 1
    return Data(x.astype(float), d.n, cnt, d.st)


def boot_p(d, fK, fK1, eps, rng):
    T = 2 * (fK1.F - fK.F); ge = 0; nb = 0; lim = int(np.floor(ALPHA * (B + 1))) - 1  # reject iff ge <= lim
    for _ in range(B):
        db = simulate(d, fK, eps, rng)
        bK = em(db, fK.par, eps, c=fK.c, w=fK.w)
        bK1 = fit_next(db, bK, eps, rng)
        nb += 1; ge += 2 * (bK1.F - bK.F) >= T - 1e-6
        if ge > lim: break
    return T, (1 + ge) / (nb + 1), ge <= lim, nb


def chains(par): return sum(1 for k in range(1, len(par)) if par[k] != 0)


def sizelab(R):
    from scipy.optimize import linear_sum_assignment
    N, K = R.shape; m = R.sum(0); n = np.floor(m).astype(int); r = N - n.sum()
    n[np.argsort(-(m - n))[:r]] += 1
    slots = np.repeat(np.arange(K), n)
    C = -np.log(np.clip(R, 1e-300, None))[:, slots]
    _, col = linear_sum_assignment(C); return slots[col]


def est_pi(a, n, rng):
    """VAF-only mixture: trunk pinned + K-1 free ccfs + noise (1/n); joint EM; K=1..5 by BIC; returns (PI, K, table)."""
    LF = ll_mat(a, n, CG); lU = -np.log(n); p = pr(CG); lp, l1p = np.log(p), np.log(1 - p)
    nu, inv = np.unique(n, return_inverse=True); T = np.log1p(-(1 - p)[None, :] ** nu[:, None])
    v = a / n; N = len(a); tab = []
    for K in range(1, 6):
        starts = [np.zeros(0)] if K == 1 else [np.quantile(v[v < 0.999] if (v < 0.999).sum() > K else v, np.linspace(0.1, 0.9, K - 1))]
        if K > 1:
            for _ in range(3): starts.append(np.sort(rng.uniform(0.02, 0.98, K - 1)))
        best = None
        for s0 in starts:
            idx = np.concatenate([[999], gidx(s0)]).astype(int); w = np.full(K, 1.0 / K); pi = 0.02; prev = -np.inf
            for _ in range(500):
                L = np.concatenate([np.log1p(-pi) + np.log(w)[None, :] + LF[:, idx], (np.log(pi) + lU)[:, None]], 1)
                m = L.max(1, keepdims=True); tot = m[:, 0] + np.log(np.exp(L - m).sum(1)); ll = tot.sum()
                R = np.exp(L - tot[:, None])
                pi = float(np.clip(R[:, K].mean(), 1e-6, 0.5)); w = np.clip(R[:, :K].sum(0), 1e-12, None); w /= w.sum()
                if K > 1:
                    Rk = R[:, 1:K]; Ru = np.zeros((len(nu), K - 1)); np.add.at(Ru, inv, Rk)
                    S = (Rk.T @ a)[:, None] * lp[None, :999] + (Rk.T @ (n - a))[:, None] * l1p[None, :999] - Ru.T @ T[:, :999]
                    idx[1:] = np.argmax(S, 1)
                if ll - prev < 1e-7: break
                prev = ll
            if best is None or ll > best[0]: best = (ll, pi)
        bic = -2 * best[0] + (2 * K - 1) * np.log(N)
        tab.append((K, round(best[0], 2), round(bic, 2), best[1]))
    k = min(tab, key=lambda r: r[2])
    return k[3], k[0], tab


def run(W, eps=0.0):
    global PI
    ids, a, n, pairs = load(W)
    if 'A8_PI' in os.environ: PI = float(os.environ['A8_PI']); tab = 'fixed'
    else:
        PI, kpi, tab = est_pi(a, n, np.random.default_rng(SEED + 1))
    print('PI', PI, tab, flush=True)
    if PI > 0:
        open(f'{W}/work/a8_pi.txt', 'w').write(f'{PI}\n{tab}\n')
    P = np.array(pairs, float).reshape(-1, 6)
    st = Struct(len(a), P[:, 0].astype(int), P[:, 1].astype(int))
    d = Data(a, n, P[:, 2:], st); rng = np.random.default_rng(SEED)
    fK = em(d, [-1], eps, c=[1.0], w=[1.0]); path = []
    while len(fK.par) < KMAX:
        fK1 = fit_next(d, fK, eps, rng)
        T, p, rej, nb = boot_p(d, fK, fK1, eps, rng)
        path.append((len(fK.par), round(T, 1), round(p, 3), nb))
        if not rej: break
        fK = fK1
    K = len(fK.par)
    # final tree choice at K
    best = fK
    if 2 < K <= 5:
        z = fK.R.argmax(1); cands = []
        for par in trees(K):
            cands.append((par, dict(c=fK.c, w=fK.w))); cands.append((par, dict(z0=z)))
        fits = []
        short = sorted(((em(d, par, eps, iters=NSCREEN, **kw).F, i) for i, (par, kw) in enumerate(cands)), key=lambda x: -x[0])
        for _, i in short[:3 * NKEEP]:
            par, kw = cands[i]; fits.append(em(d, par, eps, **kw))
        fits.append(fK)
        top = max(f.F for f in fits)
        best = sorted([f for f in fits if f.F > top - TIE], key=lambda f: (chains(f.par), -f.F))[0]
    z = sizelab(best.R); par = list(best.par); c = best.c
    used = [k for k in range(K) if (z == k).any() or k == 0]
    def up(k):
        while k not in used: k = par[k]
        return k
    newpar = [-1 if k == 0 else used.index(up(par[k])) for k in used]
    z = np.array([used.index(x) for x in z]); c = c[used]; K = len(used)
    with open(f'{W}/a8_map.tsv', 'w') as f:
        f.write('mutation_id\tclone_id\tccf\n')
        for m, k in zip(ids, z): f.write(f'{m}\t{k}\t{c[k]:.4f}\n')
    def nw(k):
        kids = [x for x in range(K) if newpar[x] == k]
        return (f"({','.join(nw(x) for x in kids)}){k}" if kids else str(k))
    open(f'{W}/a8_map.nwk', 'w').write(f'({nw(0)})root;\n')
    return K, [round(x, 3) for x in c], newpar, path, f'PI={PI:.4g}'


if __name__ == '__main__':
    t = time.time(); eps = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    r = run(sys.argv[1], eps)
    print(sys.argv[1], *r, f'{time.time() - t:.1f}s', flush=True)
