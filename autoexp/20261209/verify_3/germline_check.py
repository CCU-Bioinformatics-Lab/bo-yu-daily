"""Independent re-parse of HG008 N-P pileup at the 50k sites (keep coordinates), compare with
hg008_np_het.tsv, then probe the 0.15-0.85 rho: VAF shape, depth strata, clustered sites, simulation."""
import re, sys, collections
import numpy as np
D = '/bip8_disk/boyu114/autoexp_20261209_data'
sites = {}
for l in open(f'{D}/hg008_het_sites50k.tsv'):
    c, p, r, a = l.split(); sites[(c, int(p))] = (r.upper(), a.upper())
rec = []
other_tot = 0; del_tot = 0
for l in open(f'{D}/hg008_np_pileup.txt'):
    c, p, _, dep, bases = l.split('\t')[:5]; k = (c, int(p))
    out = []; i = 0
    while i < len(bases):
        ch = bases[i]
        if ch == '^': i += 2; continue
        if ch == '$': i += 1; continue
        if ch in '+-':
            m = re.match(r'\d+', bases[i+1:]); i += 1 + len(m.group()) + int(m.group()); continue
        out.append(ch.upper()); i += 1
    cnt = collections.Counter(out); r, a = sites[k]
    assert len(out) == int(dep), (k, len(out), dep)
    rec.append((c, int(p), cnt[r], cnt[a], sum(v for b, v in cnt.items() if b not in (r, a, '*', '#')), cnt['*'] + cnt['#']))
old = [tuple(map(int, l.split())) for l in list(open(f'{D}/hg008_np_het.tsv'))[1:]]
mine = [(x[2], x[3]) for x in rec if x[2] + x[3] > 0]
print('pileup rows', len(rec), 'mine r+a>0', len(mine), 'old', len(old), 'identical', mine == old)
arr = np.array([x[2:] for x in rec], float); R, A, O, DL = arr.T; d = R + A
print(f'other-base frac {O.sum()/(d+O).sum():.4f}  deletion frac {DL.sum()/(d+O+DL).sum():.4f}')
ok = d >= 20; v = A[ok] / d[ok]
print(f'd>=20: n {ok.sum()}  VAF<0.15 {np.mean(v<0.15):.3f}  >0.85 {np.mean(v>0.85):.3f}  >0.9 {np.mean(v>0.9):.3f}  mean VAF all {A[ok].sum()/d[ok].sum():.3f}')
def rho(a, d, p=None):
    if p is None: p = a.sum() / d.sum()
    z = (a - d*p) / np.sqrt(d*p*(1-p)); Dd = np.mean(z**2); return (Dd - 1) / (d.mean() - 1), p, z
m = ok & (A/np.maximum(d,1) >= 0.15) & (A/np.maximum(d,1) <= 0.85)
a, dd = A[m], d[m]; r_, p, z = rho(a, dd); keep = np.abs(z) < 5
print(f'0.15-0.85: n {m.sum()} mean VAF {p:.3f} rho {r_:.4f} robust {rho(a[keep], dd[keep])[0]:.4f}')
vv = a / dd
h, e = np.histogram(vv, bins=np.linspace(0.15, 0.85, 15))
print('VAF hist 0.15-0.85 (0.05 bins):', h.tolist())
print(f'skew of VAF: mean {vv.mean():.3f} median {np.median(vv):.3f}; share <0.5 {np.mean(vv<0.5):.3f} >0.5 {np.mean(vv>0.5):.3f}')
# null: simulate binomial and BB at same depths with truncation, compare histogram & estimator
rng = np.random.default_rng(0)
def simrho(rt, pp=0.5, reps=3):
    out = []
    dsim = d[ok].astype(int)
    for _ in range(reps):
        q = rng.beta(pp*(1-rt)/rt, (1-pp)*(1-rt)/rt, len(dsim)) if rt > 0 else np.full(len(dsim), pp)
        x = rng.binomial(dsim, q); vs = x / dsim; mm = (vs >= 0.15) & (vs <= 0.85)
        rr, _, zz = rho(x[mm].astype(float), dsim[mm].astype(float)); k2 = np.abs(zz) < 5
        out.append((rho(x[mm][k2].astype(float), dsim[mm][k2].astype(float))[0], np.histogram(vs[mm], bins=e)[0]))
    return out
for rt in (0.0, 0.02):
    s = simrho(rt, p)
    print(f'sim true rho {rt}, p {p:.3f}: robust-trunc rho {np.mean([x[0] for x in s]):.4f}; hist (scaled to n) {(np.mean([x[1] for x in s],0)*m.sum()/np.mean([x[1].sum() for x in s])).round().astype(int).tolist()}')
# depth strata
med = np.median(d[ok])
for lo, hi in ((0, 0.7), (0.7, 1.3), (1.3, 10)):
    mm = m & (d >= lo*med) & (d < hi*med); rr, pp, zz = rho(A[mm], d[mm]); k2 = np.abs(zz) < 5
    print(f'depth {lo}-{hi}x median({med:.0f}): n {mm.sum()} VAF {pp:.3f} robust rho {rho(A[mm][k2], d[mm][k2])[0]:.4f}')
# clustered sites (neighbour in list within 2 kb) vs isolated; and neighbourhood of sites with VAF>0.9 (artifact regions)
pos = collections.defaultdict(list)
for i, x in enumerate(rec): pos[x[0]].append((x[1], i))
nb = np.zeros(len(rec), bool); hiv = np.zeros(len(rec), bool)
vall = A / np.maximum(d, 1)
for c, L in pos.items():
    L.sort()
    for j in range(len(L)):
        for k2 in (j-1, j+1):
            if 0 <= k2 < len(L) and abs(L[k2][0] - L[j][0]) < 100_000 and ok[L[k2][1]] and (vall[L[k2][1]] > 0.9 or vall[L[k2][1]] < 0.1):
                hiv[L[j][1]] = True
for name, f in (('neighbour (100kb) is hom-like', hiv), ('no hom-like neighbour', ~hiv)):
    mm = m & f; rr, pp, zz = rho(A[mm], d[mm]); k2 = np.abs(zz) < 5
    print(f'{name}: n {mm.sum()} VAF {pp:.3f} robust rho {rho(A[mm][k2], d[mm][k2])[0]:.4f}')
# chr1 first 10 Mb style check: per-chromosome rho spread
cs = np.array([x[0] for x in rec])
per = []
for c in sorted(set(cs)):
    mm = m & (cs == c)
    if mm.sum() > 500:
        rr, pp, zz = rho(A[mm], d[mm]); k2 = np.abs(zz) < 5; per.append((c, int(mm.sum()), round(rho(A[mm][k2], d[mm][k2])[0], 4)))
print('per-chrom robust rho:', per)
np.savetxt('autoexp/20261209/verify_3/hg008_np_sites_counts.tsv', np.array([(x[0], x[1], x[2], x[3]) for x in rec], dtype=object), fmt='%s', delimiter='\t', header='chr\tpos\tref\talt', comments='')
