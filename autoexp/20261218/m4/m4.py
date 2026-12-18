"""M4 = M2b with the bad-site component INSIDE the fitted likelihood (M2b has it only in the bootstrap null).
Each SNV is a bad site with prob PI: alt reads are lost at RATE (alt -> ref only; no extra ref -> alt). Likelihoods:
  VAF:  (1-PI) beta-binomial(p(c), site spread R0) + PI zero-truncated binomial(c (1-RATE))
  pair: mixture over which of the two SNVs is bad (4 cases), exact EM (case responsibilities in the M-step)
Bootstrap: same generative model (M2b drew bad sites with symmetric error, which gave low-CCF SNVs a VAF of ~0.4 and inflated the null).
PI, RATE, R0 as frozen in 20261215 (labelled reference sample); A7_RV is set to R0. K test, search and alpha unchanged.
usage: SC7_E=0.016 A7_RV=1.8 A7_ARM=m4 M2B_PI=0.0084 M2B_RATE=0.442 M2B_R0=1.8 python3 m4.py <W> <eps>"""
import sys, os, time
import numpy as np
from scipy.special import gammaln, logsumexp
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261215/m2')
import m2
A = m2.A
PI, RATE, R0 = float(os.environ['M2B_PI']), float(os.environ['M2B_RATE']), float(os.environ['M2B_R0'])
LO = [(0, 0, 2 * np.log(1 - PI)), (1, 0, np.log(PI) + np.log(1 - PI)), (0, 1, np.log(PI) + np.log(1 - PI)), (1, 1, 2 * np.log(PI))]

_bb = A.ll_bb
def ll(a, n, ccf):
    p = np.clip(np.asarray(ccf, float) * (1 - RATE), 1e-6, 1 - 1e-6)[None, :]; a_, n_ = a[:, None], n[:, None]
    o = gammaln(n_ + 1) - gammaln(a_ + 1) - gammaln(n_ - a_ + 1) + a_ * np.log(p) + (n_ - a_) * np.log1p(-p) - np.log(-np.expm1(n_ * np.log1p(-p)))
    return np.logaddexp(np.log(1 - PI) + _bb(a, n, ccf), np.log(PI) + o)
A.ll_bb = ll

def q4(cA, cB, mAB, mBA, eps):
    """list over the 4 bad-site cases of pattern probs (...,4)"""
    cA, cB = np.broadcast_arrays(np.asarray(cA, float), np.asarray(cB, float))
    p11 = np.where(mAB, cB, np.where(mBA, cA, 0.0)); p = np.clip(np.stack([p11, cA - p11, cB - p11, 1 - cA - cB + p11], -1), 0, 1); p = p / p.sum(-1, keepdims=True); out = []
    for oA, oB, _ in LO:
        eA, eB = RATE if oA else eps, RATE if oB else eps; sA, sB = 1 - eA, 1 - eB
        q = np.stack([p[..., 0] * sA * sB, p[..., 0] * sA * eB + p[..., 1] * sA, p[..., 0] * eA * sB + p[..., 2] * sB, p[..., 0] * eA * eB + p[..., 1] * eA + p[..., 2] * eB + p[..., 3]], -1)
        q = q * (1 - 4 * A.E) + A.E; out.append(q / q.sum(-1, keepdims=True))
    return out

def psi(d, c, M, eps):
    """(4, E, K*K) case log-liks"""
    c = np.asarray(c, float); K = len(c)
    return np.stack([d.cnt @ np.log(q).reshape(K * K, 4).T + l for q, (_, _, l) in zip(q4(c[:, None], c[None, :], M, M.T, eps), LO)])

def mstep(d, R, Re, c, par, eps, sweeps=2):
    K = len(c); w = np.clip(R.mean(0), 1e-12, None); w /= w.sum(); c = c.copy()
    if K == 1: return c, w
    M = A.anc(par); SV = R.T @ d.LF[:, :999]; G = A.G; Wp = None
    if len(d.cnt):
        s = psi(d, c, M, eps); r = np.exp(s - logsumexp(s, 0)) * Re[None]
        Wp = np.einsum('oek,ep->okp', r, d.cnt).reshape(4, K, K, 4)
    kids = [[x for x in range(K) if par[x] == k] for k in range(K)]
    for _ in range(sweeps):
        for k in range(1, K):
            lo = sum(c[x] for x in kids[k]); p = par[k]; hi = c[p] - sum(c[x] for x in kids[p] if x != k)
            ok = (G >= lo - 1e-9) & (G <= hi + 1e-9)
            if not ok.any(): continue
            g = G[ok]; f = SV[k, ok].copy()
            if Wp is not None:
                for B in range(K):
                    if B == k:
                        for o, q in enumerate(q4(g, g, True, True, eps)): f += np.log(q) @ Wp[o, k, k]
                        continue
                    if Wp[:, k, B].any():
                        for o, q in enumerate(q4(g, c[B], M[k, B], M[B, k], eps)): f += np.log(q) @ Wp[o, k, B]
                    if Wp[:, B, k].any():
                        for o, q in enumerate(q4(c[B], g, M[B, k], M[k, B], eps)): f += np.log(q) @ Wp[o, B, k]
            c[k] = g[int(np.argmax(f))]
    return c, w

def em(d, par, eps, c=None, w=None, z0=None, iters=A.MAXIT):
    K = len(par); st = d.st; M = A.anc(par)
    if z0 is not None:
        R = np.eye(K)[z0]; Re = R[st.pi][:, :, None] * R[st.pj][:, None, :]; c0 = np.ones(K)
        for k in range(1, K):
            m = z0 == k; c0[k] = (d.a[m].sum() / max(d.n[m].sum(), 1)) if m.any() else 0.05
        c, w = mstep(d, R, Re.reshape(len(st.pi), -1), A.feasible(c0, par), par, eps)
    else: c = A.feasible(c, par); w = np.asarray(w, float) / np.sum(w)
    prev = F = -np.inf; R = None
    for _ in range(iters):
        P = logsumexp(psi(d, c, M, eps), 0) if len(d.cnt) else np.zeros((0, K * K))
        F, R, Re = st.estep(A.unary(d, c, w), P, K)
        if F - prev < A.TOL: break
        prev = F; c, w = mstep(d, R, Re, c, par, eps)
    return A.Fit(F, c, w, list(par), R)
A.mstep, A.em = mstep, em

def simulate(d, fit, eps, rng):
    K = len(fit.par); N = len(d.a); z = rng.choice(K, size=N, p=fit.w); out = rng.random(N) < PI; m = rng.gamma(1 / R0, R0, size=N)
    Ev = np.clip(A.E_VAF * m, 0, .45); ep = np.where(out, RATE, np.clip(eps * m, 0, .45)); cz = fit.c[z]
    p = np.where(out, cz * (1 - RATE), cz * (1 - Ev) + (1 - cz) * Ev); M = A.anc(fit.par); ni = d.n.astype(int)
    sa = np.zeros(N, int); stt = np.zeros(N, int); cnt = np.zeros((0, 4))
    if len(d.ntot):
        zi, zj = z[d.st.pi], z[d.st.pj]; Q = m2.qpat_site(fit.c[zi], fit.c[zj], M[zi, zj], M[zj, zi], ep[d.st.pi], ep[d.st.pj])
        cnt = np.array([rng.multinomial(int(t), q) for t, q in zip(d.ntot, Q)], float).reshape(-1, 4)
        np.add.at(sa, d.st.pi, (cnt[:, 0] + cnt[:, 1]).astype(int)); np.add.at(sa, d.st.pj, (cnt[:, 0] + cnt[:, 2]).astype(int))
        np.add.at(stt, d.st.pi, cnt.sum(1).astype(int)); np.add.at(stt, d.st.pj, cnt.sum(1).astype(int))
    rest = np.maximum(ni - stt, 0); sa = np.minimum(sa, ni); x = sa + rng.binomial(rest, p)
    for _ in range(200):
        bad = (x == 0) & (rest > 0)
        if not bad.any(): break
        x[bad] = sa[bad] + rng.binomial(rest[bad], p[bad])
    x[x == 0] = 1
    return A.Data(x.astype(float), d.n, cnt, d.st)
A.simulate = simulate

if __name__ == '__main__':
    os.environ.setdefault('A7_ARM', 'm4'); t = time.time(); r = A.run(sys.argv[1], float(sys.argv[2]))
    print(sys.argv[1], *r, f'{time.time() - t:.1f}s', flush=True)
