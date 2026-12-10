"""Is 'dropping top 2%/5% |z| collapses rho' diagnostic? Apply it to pure BB(0.9735, 0.0175) at real HG008 1+1 trunk depths;
also BB(0.977, 0.006) + 10% at hVAF 0.94 (A-branch-like)."""
import numpy as np
a0, d = np.load('/tmp/claude-1024/s/307346713777/scratchpad/real_trunk.npy'); d = d.astype(int); rng = np.random.default_rng(11)
def est(a, d):
    p = a.sum()/d.sum(); return max(((a-d*p)**2/(d*p*(1-p))).mean()-1, 0)/(d.mean()-1)
def drop(a, d, f):
    p = a.sum()/d.sum(); z = (a-d*p)/np.sqrt(d*p*(1-p)); o = np.argsort(-(z**2))[int(f*len(a)):]; return est(a[o], d[o])
def bb(p, r, n): return rng.beta(p*(1-r)/r, (1-p)*(1-r)/r, n)
for lab, gen in (('pure BB(0.9735,0.0175)', lambda: bb(0.9735, 0.0175, len(d))),
                 ('BB(0.98,0.006)+10% BB(0.94,0.006)', lambda: np.where(rng.random(len(d)) < 0.1, bb(0.94, 0.006, len(d)), bb(0.98, 0.006, len(d))))):
    R = np.array([[est(x, d), drop(x, d, .02), drop(x, d, .05)] for x in (rng.binomial(d, gen()).astype(float) for _ in range(200))])
    print(f'{lab}: rho-hat {np.median(R[:,0]):.4f}, drop2% {np.median(R[:,1]):.4f}, drop5% {np.median(R[:,2]):.4f}')
a0 = a0.astype(float); print(f'REAL: rho-hat {est(a0,d):.4f}, drop2% {drop(a0,d,.02):.4f}, drop5% {drop(a0,d,.05):.4f}')
