"""outer_2/regional analysis: is truncal own-HP VAF excess variance a regional shift shared with germline hets?

Truncal residual r_s = own-HP VAF - pooled mean (own HP = snv_hp; VAF = alt/(alt+ref) on that HP).
Germline het analog: on reads phased to the HP carrying the het's ALT allele, alt fraction a = alt/(alt+ref);
residual g = a - pooled mean. Same orientation as truncal (alt allele on its own HP; ref reads = 'wrong' allele).
Also refHP side (fraction of ref on ref-carrying HP) and HP depth balance (CN proxy).
Excess variance = var(r) - mean binomial var p(1-p)/n. Explained = covariance-based (pred fitted by OLS) minus
the noise var of the predictor handled by OLS; R2_excess = (var(r) - var(resid)) / excess.
Usage: python3 analyze.py PLATFORM DATA_HP LABELS HETS
"""
import sys
import numpy as np
import pandas as pd

plat, dpath, lpath, hpath = sys.argv[1:5]
d = pd.read_csv(dpath, sep='\t')
l = pd.read_csv(lpath, sep='\t')
d = d.merge(l[['mutation_id', 'layer']], on='mutation_id')
d = d[(d.layer == 'truncal') & d.snv_hp.isin(['HP1', 'HP2'])].copy()
d['chrom'] = d.mutation_id.str.split('_').str[0]
d['pos'] = d.mutation_id.str.split('_').str[1].astype(int)
h1 = d.snv_hp == 'HP1'
d['alt'] = np.where(h1, d.alt_hp1, d.alt_hp2)
d['ref'] = np.where(h1, d.ref_hp1, d.ref_hp2)
d['n'] = d.alt + d.ref
d = d[d.n >= 5].copy()
d['v'] = d.alt / d.n
p0 = d.alt.sum() / d.n.sum()
d['r'] = d.v - p0
binv = (p0 * (1 - p0) / d.n).mean()
tv = d.r.var()
print(f'== {plat}: truncal n={len(d)} pooled VAF={p0:.4f} var={tv:.5f} binom={binv:.5f} '
      f'dispersion={tv / binv:.2f} excess={tv - binv:.5f}')

g = pd.read_csv(hpath, sep='\t')
g = g[g.one_one == 1].copy()
g['n'] = g.altHP_alt + g.altHP_ref
g = g[g.n >= 5].copy()
g['a'] = g.altHP_alt / g.n
q0 = g.altHP_alt.sum() / g.n.sum()
g['g'] = g.a - q0
gb = (q0 * (1 - q0) / g.n).mean()
# ref-allele side: fraction of ALT on refHP reads (mirror error)
g['nr'] = g.refHP_alt + g.refHP_ref
g['dep_bal'] = g.n / (g.n + g.nr) - 0.5
print(f'germline hets (1+1, altHP depth>=5): {len(g)}  pooled altHP alt-frac={q0:.4f} var={g.g.var():.5f} '
      f'binom={gb:.5f} dispersion={g.g.var() / gb:.2f}')
print(f'  depth balance altHP/(altHP+refHP) mean={g.dep_bal.mean() + .5:.4f} sd={g.dep_bal.std():.4f}')

# robust variant: drop truncal with ref>=30%
def excess_r2(y, x, nvec, pp):
    m = ~np.isnan(x)
    y, x, nn = y[m], x[m], nvec[m]
    if m.sum() < 30:
        return np.nan, np.nan, m.sum()
    b = np.polyfit(x, y, 1)
    res = y - np.polyval(b, x)
    ex = y.var() - (pp * (1 - pp) / nn).mean()
    return (y.var() - res.var()) / ex, np.corrcoef(x, y)[0, 1], m.sum()

# 1. distance-binned correlation
bins = [(0, 1e3), (1e3, 1e4), (1e4, 1e5), (1e5, 1e6)]
gs = {c: x.sort_values('pos') for c, x in g.groupby('chrom')}
ds = {c: x.sort_values('pos') for c, x in d.groupby('chrom')}
print('\n1. residual correlation by distance (pairs; noise-corrected corr = cov / sqrt(excess_x * excess_y))')
exr = tv - binv
exg = g.g.var() - gb
for lo, hi in bins:
    tt, tg, gg = [], [], []
    for c, x in ds.items():
        P, R = x.pos.values, x.r.values
        for i in range(len(P)):
            for j in range(i + 1, len(P)):
                dd = P[j] - P[i]
                if dd >= hi:
                    break
                if dd >= lo:
                    tt.append((R[i], R[j]))
        if c in gs:
            Gp, Gr = gs[c].pos.values, gs[c].g.values
            for i in range(len(P)):
                a1, b1 = np.searchsorted(Gp, P[i] - hi), np.searchsorted(Gp, P[i] - lo)
                a2, b2 = np.searchsorted(Gp, P[i] + lo), np.searchsorted(Gp, P[i] + hi)
                for k in list(range(a1, b1)) + list(range(a2, b2)):
                    tg.append((R[i], Gr[k]))
    # germline-germline: sample
    rng = np.random.default_rng(1)
    for c, x in gs.items():
        Gp, Gr = x.pos.values, x.g.values
        idx = rng.choice(len(Gp), min(len(Gp), 3000), replace=False)
        for i in idx:
            a2, b2 = np.searchsorted(Gp, Gp[i] + lo), np.searchsorted(Gp, Gp[i] + hi)
            if b2 > a2:
                ks = rng.integers(a2, b2, size=min(5, b2 - a2))
                for k in ks:
                    if k != i:
                        gg.append((Gr[i], Gr[k]))
    out = []
    for name, arr, ea, eb in [('truncal-truncal', tt, exr, exr), ('truncal-germline', tg, exr, exg),
                              ('germline-germline', gg, exg, exg)]:
        arr = np.array(arr)
        if len(arr) < 20:
            out.append(f'{name}: n={len(arr)}'); continue
        cv = np.cov(arr[:, 0], arr[:, 1])[0, 1]
        out.append(f'{name}: n={len(arr)} r={np.corrcoef(arr[:, 0], arr[:, 1])[0, 1]:.3f} '
                   f'r_corr={cv / np.sqrt(ea * eb):.3f}')
    print(f'  {int(lo)}-{int(hi)} bp: ' + ' | '.join(out))

# 2. R2 of predicting truncal residual from window means
print('\n2. R2 (fraction of truncal EXCESS variance explained, OLS on window mean)')
for sub, dd_ in [('all', d), ('ref<30%', d[d.v > 0.7])]:
    pp = sub == 'all' and p0 or dd_.alt.sum() / dd_.n.sum()
    y = (dd_.v - pp).values
    for W in [10_000, 50_000, 200_000]:
        xg, xgw, xt, xdb = [], [], [], []
        for _, row in dd_.iterrows():
            c, p = row.chrom, row.pos
            if c in gs:
                Gx = gs[c]
                a, b = np.searchsorted(Gx.pos.values, p - W), np.searchsorted(Gx.pos.values, p + W)
                sl = Gx.iloc[a:b]
                xg.append(sl.g.mean() if len(sl) else np.nan)
                xgw.append((sl.altHP_alt.sum() / sl.n.sum() - q0) if len(sl) else np.nan)
                xdb.append(sl.dep_bal.mean() if len(sl) else np.nan)
            else:
                xg.append(np.nan); xgw.append(np.nan); xdb.append(np.nan)
            Tx = ds[c]
            a, b = np.searchsorted(Tx.pos.values, p - W), np.searchsorted(Tx.pos.values, p + W)
            sl = Tx.iloc[a:b]
            sl = sl[sl.pos != p]
            xt.append(sl.r.mean() if len(sl) else np.nan)
        nn = dd_.n.values
        res = []
        for name, x in [('germ mean', xg), ('germ pooled', xgw), ('germ depth-bal', xdb), ('other truncal', xt)]:
            r2, rr, k = excess_r2(y, np.array(x, float), nn, pp)
            res.append(f'{name}: R2ex={r2:.3f} r={rr:.3f} n={k}')
        print(f'  [{sub}] +-{W // 1000} kb: ' + ' | '.join(res))

# 3. known clusters
print('\n3. known high-ref truncal clusters')
for c, s, e in [('chr20', 30_150_000, 30_350_000), ('chrX', 103_960_000, 104_070_000)]:
    t = d[(d.chrom == c) & (d.pos >= s) & (d.pos < e)]
    G = g[(g.chrom == c) & (g.pos >= s) & (g.pos < e)]
    print(f'  {c}:{s}-{e} truncal n={len(t)} meanVAF={t.v.mean():.3f} (pooled {p0:.3f}); '
          f'hets n={len(G)} altHP alt-frac={G.altHP_alt.sum() / max(1, G.n.sum()):.4f} (pooled {q0:.4f}) '
          f'depth bal={G.dep_bal.mean() + .5:.3f}')
    for _, x in t.iterrows():
        Gn = G[(G.pos - x.pos).abs() < 10_000]
        print(f'    {x.pos} VAF={x.v:.2f} n={x.n}  hets+-10kb n={len(Gn)} '
              f'altfrac={Gn.altHP_alt.sum() / max(1, Gn.n.sum()):.3f} depbal={Gn.dep_bal.mean() + .5:.3f}')
