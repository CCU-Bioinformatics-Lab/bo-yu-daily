"""Item 2b: real HG008 trunk (cluster0 at rho 0.02, 1+1, own depth>=15): is a single BB enough, or does a
low component (absorbed near-clonal subclone) improve the fit? Also hVAF-bin observed vs expected under BB."""
import numpy as np
from scipy.special import betaln, gammaln
from scipy.optimize import minimize
a, d = np.load('/tmp/claude-1024/s/307346713777/scratchpad/real_trunk.npy')
def lbb(a, d, p, r):
    k = (1 - r) / r; al, be = p * k, (1 - p) * k
    return gammaln(d+1) - gammaln(a+1) - gammaln(d-a+1) + betaln(a+al, d-a+be) - betaln(al, be)
sig = lambda x: 1 / (1 + np.exp(-x))
f1 = lambda t: -lbb(a, d, sig(t[0]), sig(t[1])).sum()
r1 = min((minimize(f1, x0, method='Nelder-Mead') for x0 in ([3.6, -4], [3.6, -5], [3.6, -3])), key=lambda r: r.fun)
p1, rh1 = sig(r1.x[0]), sig(r1.x[1])
print(f'single BB MLE: p {p1:.4f} rho {rh1:.4f}  logL {-r1.fun:.1f}')
def f2(t):
    p, r, w, p2 = sig(t[0]), sig(t[1]), sig(t[2]), sig(t[3])
    return -np.logaddexp(np.log(1-w) + lbb(a, d, p, r), np.log(w) + lbb(a, d, p2, r)).sum()
best = min((minimize(f2, x0, method='Nelder-Mead', options={'maxiter': 8000, 'xatol': 1e-6, 'fatol': 1e-6})
            for x0 in ([3.7, -5, -3, 1.7], [3.7, -6, -2.5, 2.0], [3.6, -5.5, -4, 1.5], [3.7, -5, -2, 2.2])), key=lambda r: r.fun)
p, r, w, p2 = sig(best.x)
print(f'2-comp (shared rho): main p {p:.4f}, low p2 {p2:.3f} (CCF~{p2/p:.2f}), weight {w:.3f} (~{w*len(a):.0f} SNVs), rho {r:.4f}, logL {-best.fun:.1f}; '
      f'dLogL {r1.fun-best.fun:.1f} (2 extra params; BIC needs > {np.log(len(a)):.1f})')
# observed vs expected hVAF bins under single BB MLE
rng = np.random.default_rng(3); bins = [0, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0001]
obs = np.histogram(a/d, bins)[0]
ex = np.mean([np.histogram(rng.binomial(d.astype(int), rng.beta(p1*(1-rh1)/rh1, (1-p1)*(1-rh1)/rh1, len(d)))/d, bins)[0] for _ in range(300)], 0)
print('hVAF bins', bins[:-1]); print('  observed', obs.tolist()); print('  BB-MLE expected', np.round(ex, 1).tolist())
