"""M6d = M6c + three repairs of false splits (same noise parameters, same test level 1%):
 (1) size: a K+1 fit only counts if every group holds >= 5 SNVs (MAP) -- 5 is the clone definition used in scoring, not tuned; else T = 0.
 (2) merge-back: after the K+1 fit, every pair of its groups is merged and refitted at K; a better K fit replaces the old one before T is computed
     (the K fit could sit in a local optimum, which inflates T).
 (3) residual seeds: the K+1 search also starts from a small group (2% of SNVs) at the CCF where the VAFs leave most unexplained (top 2 maxima of the
     mixture directional derivative), under every parent -- the old starts (halving a group by VAF or discordant pairs) missed small outlying clones.
All are applied identically to every bootstrap replicate. env M6D_OFF=size|merge|seed switches one off. usage: M6_PAR=... python3 m6d.py <W>  -> W/kpath6d[_nosize|_nomerge|_noseed].tsv"""
import sys, os, itertools
import numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261218/real11'); import m6c as m
from scipy import stats
A = m.A; OFF = os.environ.get('M6D_OFF', ''); MIN = 0 if OFF == 'size' else 5

def screen(d, cands, eps, nkeep=A.NKEEP):
    if not cands: return None
    short = sorted([(A.em(d, par, eps, iters=A.NSCREEN, **kw).F, i) for i, (par, kw) in enumerate(cands)], key=lambda x: -x[0]); best = None; seen = 0
    for _, i in short[:nkeep + 6]:
        if seen >= nkeep and best is not None: break
        par, kw = cands[i]; f = A.em(d, par, eps, **kw); seen += 1
        if np.bincount(f.R.argmax(1), minlength=len(par)).min() >= MIN and (best is None or f.F > best.F): best = f
    return best
A.screen = screen

def seeds(d, fit, om=.02):
    L = d.LF; ix = A.gidx(fit.c); g = np.log(np.maximum(fit.w, 1e-300))[None] + L[:, ix]; mx = g.max(1, keepdims=True); mix = mx[:, 0] + np.log(np.exp(g - mx).sum(1))
    G = A.CG[:999:10]; J = A.gidx(G); r = np.exp(np.minimum(L[:, J] - mix[:, None], 50)); D = np.log(1 - om + om * r).sum(0); K = len(fit.par); out = []
    loc = [q for q in range(len(G)) if D[q] > 0 and D[q] >= D[max(q - 1, 0)] and D[q] >= D[min(q + 1, len(G) - 1)]]
    for q in sorted(loc, key=lambda q: -D[q])[:2]:
        for j in range(K):
            if fit.c[j] > G[q] + .01: out.append((list(fit.par) + [j], dict(c=np.append(fit.c, G[q]), w=np.append(fit.w * (1 - om), om))))
    return out

_sc = A.split_cands
if OFF != 'seed': A.split_cands = lambda d, fit, eps: _sc(d, fit, eps) + seeds(d, fit)

def merge_back(d, fK, f1, eps):
    """best K fit among fK and all pairwise merges of f1"""
    if OFF == 'merge' or len(fK.par) == 1: return fK
    K1 = len(f1.par); best = fK
    for i, j in itertools.combinations(range(K1), 2):           # merge j into i (i = root if involved)
        if f1.par[i] == j: i, j = j, i
        if j == 0: i, j = j, i
        keep = [k for k in range(K1) if k != j]; new = {k: q for q, k in enumerate(keep)}; new[j] = new[i]
        par = [-1 if f1.par[k] == -1 else new[f1.par[k]] for k in keep]
        if any(p == k for k, p in enumerate(par)): continue
        c = f1.c[keep].copy(); w = f1.w[keep].copy(); s = f1.w[i] + f1.w[j]; w[new[i]] = s
        if i != 0: c[new[i]] = (f1.w[i] * f1.c[i] + f1.w[j] * f1.c[j]) / max(s, 1e-9)
        f = A.em(d, par, eps, c=c, w=w)
        if f.F > best.F + 1e-6: best = f
    return best

def step(d, fK, eps, rng):
    f1 = A.fit_next(d, fK, eps, rng)
    if f1 is None: return 0.0, fK, None
    fK = merge_back(d, fK, f1, eps); return max(0.0, 2 * (f1.F - fK.F)), fK, f1

if __name__ == '__main__':
    W = sys.argv[1]; eps = m.EA; BB = 99; ids, a, n, pairs = A.load(W); P = np.array(pairs, float).reshape(-1, 6)
    st = A.Struct(len(a), P[:, 0].astype(int), P[:, 1].astype(int)); d = A.Data(a, n, P[:, 2:], st); rng = np.random.default_rng(A.SEED); out = []
    fK = A.em(d, [-1], eps, c=[1.0], w=[1.0])
    while len(fK.par) < 7:
        T, fK, f1 = step(d, fK, eps, rng); nul = []; q = mx = float('nan')
        if f1 is None or T <= .05: p = pg = 1.0
        elif T > 250: p = pg = 0.0
        else:
            for _ in range(BB):
                db = A.simulate(d, fK, eps, rng); b0 = A.em(db, fK.par, eps, c=fK.c, w=fK.w); nul.append(step(db, b0, eps, rng)[0])
                if sum(x >= T for x in nul) >= 12: break
            nul = np.array(nul); pos = nul[nul > .05]; q, mx = np.quantile(nul, .95), nul.max(); p = (1 + (nul >= T).sum()) / (len(nul) + 1)
            if len(pos) < 5 or len(nul) < BB: pg = p
            else: k = pos.mean() ** 2 / pos.var(); pg = len(pos) / len(nul) * stats.gamma.sf(T, k, scale=pos.var() / pos.mean())
        out.append((len(fK.par), round(T, 2), round(p, 3), f'{pg:.2e}', len(nul), round(float(q), 2), round(float(mx), 2), '' if f1 is None else '/'.join(f'{x:.3f}:{y:.3f}' for x, y in zip(f1.c, f1.w))))
        if pg > .1 or f1 is None: break
        fK = f1
    open(W + '/kpath6d' + {'size': '_nosize', 'merge': '_nomerge', 'seed': '_noseed'}.get(OFF, '') + '.tsv', 'w').write(''.join('\t'.join(map(str, o)) + '\n' for o in out))
