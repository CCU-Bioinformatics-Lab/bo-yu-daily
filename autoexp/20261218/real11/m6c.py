"""M6c = m6/m6.py unchanged except that the four error parameters come from env M6_PAR ("EA RV PI RATE").
M6 = M5 without double counting: reads that span a SNV pair enter the pair term only; the VAF term uses the remaining reads
(zero-truncation kept for SNVs without pairs). env M6_OFF=1 -> M5. Writes W/kpath6c.tsv. M5 = M4 (bad sites inside the likelihood) with (1) the site-error model calibrated by maximum likelihood on a labelled reference
(m5/cal.txt; the old threshold estimate missed a third of the bad sites), (2) direction-specific errors: alt -> ref EA with site spread RV,
ref -> alt ER (0.003, HG008), instead of one symmetric error, (3) full evidence written out: T, 99 bootstrap T's, gamma-tail p (as M1), so the
level can be read off later; T > 250 skips the bootstrap, and it stops early once 12 bootstrap T's exceed T (p > 0.1).
usage: python3 m5.py <W>   -> W/kpath5.tsv (K T p_emp p_gamma n_boot q95 max)"""
import sys, os, time
import numpy as np
from scipy.special import gammaln, logsumexp
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261215/m2')
EA, RV, PI, RATE = [float(x) for x in os.environ['M6_PAR'].split()]   # from real11/cal.txt
os.environ.update(SC7_E=str(EA), A7_RV=str(RV), M2B_PI='0', M2B_RATE='0.4', M2B_R0='1')
import m2
A = m2.A; A.E = 0.003   # pair floor = ref -> alt rate
from scipy import stats
from scipy.special import betaln
ER = 0.003; R0 = RV
LO = [(0, 0, 2 * np.log(1 - PI)), (1, 0, np.log(PI) + np.log(1 - PI)), (0, 1, np.log(PI) + np.log(1 - PI)), (1, 1, 2 * np.log(PI))]

def ll(a, n, ccf, trunc=True):
    c = np.asarray(ccf, float)[None, :]; a_, n_ = a[:, None], n[:, None]; lc = gammaln(n_ + 1) - gammaln(a_ + 1) - gammaln(n_ - a_ + 1)
    p = c * (1 - EA) + (1 - c) * ER; rho = np.clip(RV * (EA * c) ** 2 / (p * (1 - p)), 1e-8, .5); k = (1 - rho) / rho; al, be = p * k, (1 - p) * k
    i = lc + betaln(a_ + al, n_ - a_ + be) - betaln(al, be); i0 = betaln(al, n_ + be) - betaln(al, be)
    q = np.clip(c * (1 - RATE) + (1 - c) * ER, 1e-6, 1 - 1e-6); o = lc + a_ * np.log(q) + (n_ - a_) * np.log1p(-q); o0 = n_ * np.log1p(-q)
    z = np.logaddexp(np.log(1 - PI) + i0, np.log(PI) + o0)                # seen at all (alt >= 1), jointly for the mixture
    if not trunc: return np.logaddexp(np.log(1 - PI) + i, np.log(PI) + o)
    return np.logaddexp(np.log(1 - PI) + i, np.log(PI) + o) - np.log1p(-np.exp(np.minimum(z, -1e-12)))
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
    Ev = np.clip(EA * m, 0, .45); ep = np.where(out, RATE, np.clip(eps * m, 0, .45)); cz = fit.c[z]
    p = np.where(out, cz * (1 - RATE), cz * (1 - Ev)) + (1 - cz) * ER; M = A.anc(fit.par); ni = d.n.astype(int)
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

_init = A.Data.__init__
def init(self, a, n, cnt, st):
    _init(self, a, n, cnt, st)
    if len(cnt) and os.environ.get('M6_OFF') != '1':
        sa, sn = np.zeros(len(a)), np.zeros(len(a))
        np.add.at(sa, st.pi, cnt[:, 0] + cnt[:, 1]); np.add.at(sa, st.pj, cnt[:, 0] + cnt[:, 2]); np.add.at(sn, st.pi, cnt.sum(1)); np.add.at(sn, st.pj, cnt.sum(1))
        i = np.where(sn > 0)[0]; a2 = np.maximum(a[i] - sa[i], 0); n2 = np.maximum(n[i] - sn[i], a2)
        self.LF[i] = ll(a2, n2, A.CG, trunc=False)
A.Data.__init__ = init

if __name__ == '__main__':
    W = sys.argv[1]; eps = EA; BB = 99; ids, a, n, pairs = A.load(W)
    P = np.array(pairs, float).reshape(-1, 6); st = A.Struct(len(a), P[:, 0].astype(int), P[:, 1].astype(int))
    d = A.Data(a, n, P[:, 2:], st); rng = np.random.default_rng(A.SEED); out = []
    fK = em(d, [-1], eps, c=[1.0], w=[1.0])
    while len(fK.par) < 7:
        f1 = A.fit_next(d, fK, eps, rng); T = max(0.0, 2 * (f1.F - fK.F)); nul = []
        if T > 250: p = pg = 0.0; q = m = float('nan')
        else:
            for _ in range(BB):
                db = simulate(d, fK, eps, rng); b0 = em(db, fK.par, eps, c=fK.c, w=fK.w); nul.append(max(0.0, 2 * (A.fit_next(db, b0, eps, rng).F - b0.F)))
                if sum(x >= T for x in nul) >= 12: break
            nul = np.array(nul); pos = nul[nul > .05]; q, m = np.quantile(nul, .95), nul.max(); p = (1 + (nul >= T).sum()) / (len(nul) + 1)
            if T <= .05 or len(pos) < 5 or len(nul) < BB: pg = p
            else: k = pos.mean() ** 2 / pos.var(); pg = len(pos) / len(nul) * stats.gamma.sf(T, k, scale=pos.var() / pos.mean())
        out.append((len(fK.par), round(T, 2), round(p, 3), f'{pg:.2e}', len(nul), round(float(q), 2), round(float(m), 2), '/'.join(f'{x:.3f}:{y:.3f}' for x, y in zip(f1.c, f1.w))))
        if pg > .1: break
        fK = f1
    open(W + '/kpath6c.tsv', 'w').write(''.join('\t'.join(map(str, o)) + '\n' for o in out))
