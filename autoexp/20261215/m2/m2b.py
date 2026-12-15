"""M2b = M2 with a MIXTURE site-error null (X3: real ONT site error = low spread + ~1% outliers, not a Gamma).
Bootstrap replicate: SNV i is an outlier w.p. PI -> alt->ref error RATE for its VAF and inside its pairs; otherwise error
multiplier m_i ~ Gamma(1/R0, R0) on E (VAF) and eps (pairs). PI, RATE, R0 come from a labelled reference sample
(m2/est_mix.py), once per platform. Fitted likelihood unchanged (A7).
env: M2B_VAFBB=1 (ablation: VAF null as A7, only pairs site-aware), SC7_E, A7_RV (VAF beta-binomial in the FIT, as A7), M2B_PI, M2B_RATE, M2B_R0, A7_ARM (default m2b). usage: python3 m2b.py <W> <eps>"""
import sys, os
import numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261215/m2')
import m2  # patches A.simulate with the Gamma version; we override again below
A = m2.A
VAFBB = os.environ.get('M2B_VAFBB', '0') == '1'  # ablation switch
PI, RATE, R0 = float(os.environ['M2B_PI']), float(os.environ.get('M2B_RATE', '0.4')), float(os.environ['M2B_R0'])


def simulate_mix(d, fit, eps, rng):
    K = len(fit.par); N = len(d.a); z = rng.choice(K, size=N, p=fit.w)
    out = rng.random(N) < PI
    m = rng.gamma(1.0 / R0, R0, size=N) if R0 > 0 else np.ones(N)
    Ev = np.where(out, RATE, np.clip(A.E_VAF * m, 0, 0.45)); ep = np.where(out, RATE, np.clip(eps * m, 0, 0.45))
    cz = fit.c[z]; p = cz * (1 - Ev) + (1 - cz) * Ev
    M = A.anc(fit.par); ni = d.n.astype(int)
    if len(d.ntot):
        zi, zj = z[d.st.pi], z[d.st.pj]
        Q = m2.qpat_site(fit.c[zi], fit.c[zj], M[zi, zj], M[zj, zi], ep[d.st.pi], ep[d.st.pj])
        cnt = np.array([rng.multinomial(int(t), q) for t, q in zip(d.ntot, Q)], float).reshape(-1, 4)
    else:
        cnt = np.zeros((0, 4))
    sa = np.zeros(N, int); stt = np.zeros(N, int)
    if len(cnt):
        np.add.at(sa, d.st.pi, (cnt[:, 0] + cnt[:, 1]).astype(int)); np.add.at(sa, d.st.pj, (cnt[:, 0] + cnt[:, 2]).astype(int))
        np.add.at(stt, d.st.pi, cnt.sum(1).astype(int)); np.add.at(stt, d.st.pj, cnt.sum(1).astype(int))
    rest = np.maximum(ni - stt, 0); sa = np.minimum(sa, ni)
    if VAFBB:  # ablation: VAF part as A7 (beta-binomial with Rv), independent of the pair multipliers
        pa = A.pr(cz); v = A.bb_var(cz); rho = np.clip(v / (pa * (1 - pa)), 1e-8, 0.5); tt = (1 - rho) / rho
        draw = lambda r, q, t2: rng.binomial(r, rng.beta(q * t2, (1 - q) * t2))
        x = sa + draw(rest, pa, tt); bad = (x == 0) & (rest > 0)
        for _ in range(50):
            if not bad.any(): break
            x[bad] = sa[bad] + draw(rest[bad], pa[bad], tt[bad]); bad = (x == 0) & (rest > 0)
    else:
        x = sa + rng.binomial(rest, p); bad = (x == 0) & (rest > 0)
        for _ in range(50):
            if not bad.any(): break
            x[bad] = sa[bad] + rng.binomial(rest[bad], p[bad]); bad = (x == 0) & (rest > 0)
    x[x == 0] = 1
    return A.Data(x.astype(float), d.n, cnt, d.st)


A.simulate = simulate_mix

if __name__ == '__main__':
    import time
    os.environ.setdefault('A7_ARM', 'm2b')
    t = time.time(); eps = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    r = A.run(sys.argv[1], eps)
    print(sys.argv[1], *r, f'{time.time() - t:.1f}s', flush=True)
