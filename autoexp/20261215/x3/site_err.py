"""X3 (exploration): shape of the per-site alt->ref error on REAL HG008 truncal SNVs vs the Gamma(1/R, R) multiplier that
diplosim (--site-error-disp) and M2 both assume. Truncal = label class truncal, tcn == 2, benchmark hap known; reads on the
carrying haplotype (read HP == bench_hap) with A/R state; per-site error = ref / (alt+ref) on that HP (sites with >= 10 reads).
Compares quantiles with a Gamma-multiplier binomial simulation at the same depths (mean error matched, R from moments).
usage: python3 site_err.py <snv_table> <reads_dir> PLATFORM"""
import sys, collections, numpy as np
tab, rd, plat = sys.argv[1:4]
keep = {}
for l in open(tab):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom' or f[9] != 'truncal' or f[7] != '2' or f[5] not in ('1', '2'): continue
    keep[(f[0], f[1])] = f[5]
a = collections.Counter(); n = collections.Counter()
for l in open(f'{rd}/{plat}.reads.tsv'):
    f = l.rstrip('\n').split('\t'); hp = f[5]
    if hp == '0': continue
    for x in f[9].split(','):
        p, s = x.split(':'); k = (f[1], p)
        if k in keep and keep[k] == hp and s in 'AR': n[k] += 1; a[k] += s == 'R'
ks = [k for k in n if n[k] >= 10]
r = np.array([a[k] for k in ks], float); d = np.array([n[k] for k in ks], float)
e = r / d; mu = r.sum() / d.sum()
V = (((r - d * mu) ** 2).sum() - (d * mu * (1 - mu)).sum()) / (d * (d - 1)).sum()
R = max(V, 1e-9) / mu ** 2
rng = np.random.default_rng(1); sims = []
for _ in range(20):
    m = rng.gamma(1 / R, R, size=len(d)); sims.append(rng.binomial(d.astype(int), np.clip(mu * m, 0, 1)) / d)
sims = np.concatenate(sims)
qs = [0.5, 0.9, 0.95, 0.99, 0.999]
print(f'{plat}: truncal CN2 sites {len(ks)}, median depth {np.median(d):.0f}, mean alt->ref {mu:.4f}, R (moment) {R:.2f}')
print('quantile  real    gamma-binomial')
for q in qs: print(f'{q:<8}  {np.quantile(e, q):.3f}   {np.quantile(sims, q):.3f}')
for t in (0.1, 0.2, 0.3): print(f'frac sites error > {t}: real {np.mean(e > t):.4f}  gamma {np.mean(sims > t):.4f}')
