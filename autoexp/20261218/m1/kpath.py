"""M1: SC4's joint VAF + read-pair model, but the K test writes the whole evidence instead of stopping at alpha 0.05.
For K = 1, 2, ...: T = 2(F_{K+1} - F_K), BB = 99 bootstrap T's from the K fit (same search). Path goes on while T > 99-quantile-free rule:
p_gamma <= 0.2 (gamma tail fitted to the positive bootstrap T's, with the zero fraction), up to K = 6. The decision level is applied later.
usage: python3 kpath.py <W>  -> W/kpath.tsv : K T p_emp p_gamma n_zero q95 max"""
import sys, os
import numpy as np
from scipy import stats
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/sc4')
import sc4 as S
W = sys.argv[1]; BB = 99
ids, a, n, pairs = S.load(W + '/work/sc4'); P = np.array(pairs, float).reshape(-1, 6)
st = S.Struct(len(a), P[:, 0].astype(int), P[:, 1].astype(int)); d = S.Data(a, n, P[:, 2:], st); rng = np.random.default_rng(S.SEED)
fK = S.em(d, [-1], 0.0, c=[1.0], w=[1.0]); out = []
while len(fK.par) < 6:
    f1 = S.fit_next(d, fK, 0.0, rng); T = max(0.0, 2 * (f1.F - fK.F)); nul = []
    if T > 200: p = pg = 0.0; nz = q = m = float('nan')          # far beyond any null seen (max logged); skip the bootstrap
    else:
        for _ in range(BB):
            db = S.simulate(d, fK, 0.0, rng); b0 = S.em(db, fK.par, 0.0, c=fK.c, w=fK.w); nul.append(max(0.0, 2 * (S.fit_next(db, b0, 0.0, rng).F - b0.F)))
        nul = np.array(nul); pos = nul[nul > 0.05]; nz = len(nul) - len(pos); q, m = np.quantile(nul, .95), nul.max(); p = (1 + (nul >= T).sum()) / (BB + 1)
        if T <= 0.05 or len(pos) < 5: pg = p
        else: k = pos.mean() ** 2 / pos.var(); pg = len(pos) / BB * stats.gamma.sf(T, k, scale=pos.var() / pos.mean())
    out.append((len(fK.par), round(T, 2), round(p, 3), f'{pg:.2e}', nz, round(float(q), 2), round(float(m), 2)))
    if pg > 0.2: break
    fK = f1
open(W + '/kpath.tsv', 'w').write(''.join('\t'.join(map(str, o)) + '\n' for o in out))
