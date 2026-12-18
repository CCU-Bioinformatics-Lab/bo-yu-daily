"""M2 (autoexp 20261215; from C5 / surprise 6) = A7 with a SITE-AWARE bootstrap null.
Problem found (c5/result.txt): on trunk-only trees A7 adds a false cluster in 13/20 (K=1->2 LR median 29; VAF-only 1.4).
Cause: site-level error variation makes a few sites show both low VAF and alt/ref discordance in their same-read pairs;
A7's bootstrap draws VAF from a beta-binomial (site variation) but draws PAIRS with one global eps, so the null of the LR
is too narrow when the pair term is in the model.
Fix (null model only; the fitted likelihood is unchanged): each bootstrap replicate draws a per-SNV error multiplier
m_i ~ Gamma(mean 1, variance Rv) (the A7 overdispersion model), and uses it for BOTH the SNV's VAF error (E*m_i, binomial)
and the alt->ref error of that SNV inside its pairs (eps*m_i). VAF and pairs still come from the same reads (A4 scheme).
env: SC7_E, A7_RV, A7_ARM (default m2). usage: python3 m2.py <W> <eps>"""
import sys, os
import numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261215/m1')
import m1  # NA-safe loader + frozen A7 module (m1.A); m1's own K-test is NOT used here
A = m1.A


def qpat_site(cA, cB, mAB, mBA, eA, eB):
    """per-pair pattern probs (n,4) with SNV-specific alt->ref errors eA, eB (same form as A7 qpat)."""
    p11 = np.where(mAB, cB, np.where(mBA, cA, 0.0))
    p = np.clip(np.stack([p11, cA - p11, cB - p11, 1 - cA - cB + p11], -1), 0, 1); p = p / p.sum(-1, keepdims=True)
    sA, sB = 1 - eA, 1 - eB
    p = np.stack([p[:, 0] * sA * sB, p[:, 0] * sA * eB + p[:, 1] * sA, p[:, 0] * eA * sB + p[:, 2] * sB,
                  p[:, 0] * eA * eB + p[:, 1] * eA + p[:, 2] * eB + p[:, 3]], -1)
    p = p * (1 - 4 * A.E) + A.E
    return p / p.sum(-1, keepdims=True)


def simulate_site(d, fit, eps, rng):
    K = len(fit.par); N = len(d.a); z = rng.choice(K, size=N, p=fit.w)
    rv = max(A.RV, 1e-6); m = rng.gamma(1.0 / rv, rv, size=N)
    Ev = np.clip(A.E_VAF * m, 0, 0.45); cz = fit.c[z]
    p = cz * (1 - Ev) + (1 - cz) * Ev
    M = A.anc(fit.par); ni = d.n.astype(int)
    if len(d.ntot):
        zi, zj = z[d.st.pi], z[d.st.pj]
        Q = qpat_site(fit.c[zi], fit.c[zj], M[zi, zj], M[zj, zi], np.clip(eps * m[d.st.pi], 0, 0.45), np.clip(eps * m[d.st.pj], 0, 0.45))
        cnt = np.array([rng.multinomial(int(t), q) for t, q in zip(d.ntot, Q)], float).reshape(-1, 4)
    else:
        cnt = np.zeros((0, 4))
    sa = np.zeros(N, int); stt = np.zeros(N, int)
    if len(cnt):
        np.add.at(sa, d.st.pi, (cnt[:, 0] + cnt[:, 1]).astype(int)); np.add.at(sa, d.st.pj, (cnt[:, 0] + cnt[:, 2]).astype(int))
        np.add.at(stt, d.st.pi, cnt.sum(1).astype(int)); np.add.at(stt, d.st.pj, cnt.sum(1).astype(int))
    rest = np.maximum(ni - stt, 0); sa = np.minimum(sa, ni)
    x = sa + rng.binomial(rest, p); bad = (x == 0) & (rest > 0)
    for _ in range(50):
        if not bad.any(): break
        x[bad] = sa[bad] + rng.binomial(rest[bad], p[bad]); bad = (x == 0) & (rest > 0)
    x[x == 0] = 1
    return A.Data(x.astype(float), d.n, cnt, d.st)


A.simulate = simulate_site  # boot_p looks simulate up in A's namespace

if __name__ == '__main__':
    import time
    os.environ.setdefault('A7_ARM', 'm2')
    t = time.time(); eps = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    r = A.run(sys.argv[1], eps)
    print(sys.argv[1], *r, f'{time.time() - t:.1f}s', flush=True)
