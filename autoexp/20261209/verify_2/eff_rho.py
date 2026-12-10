"""Effective rho of own-HP VAF (hVAF) and total VAF in diplosim --site-rho data, by true CCF bin.
Moment estimator: rho = sum[(x-nH)^2 - nH(1-H)] / sum[nH(1-H)(n-1)], H = expected mean.
Also theoretical: hVAF | q ~ Bin(n_x, h(q)), h(q)=q/(q+(1-q)a), a=(1-c)/(2-c), q~Beta(c/2, rho)."""
import csv, sys, numpy as np
from scipy import stats, integrate
base = '/bip8_disk/boyu114/autoexp_20261209_data/siterho_{}/c{}/in{}/'
bins = [(0, .1), (.1, .3), (.3, .5), (.5, .7), (.7, .9), (.9, .99), (.99, 1.01)]

def theo(c, rho):
    v = c / 2; a = (1 - c) / (2 - c); k = (1 - rho) / rho
    h = lambda q: q / (q + (1 - q) * a)
    b = stats.beta(v * k, (1 - v) * k)
    m1 = integrate.quad(lambda q: h(q) * b.pdf(q), 0, 1, limit=200)[0]
    m2 = integrate.quad(lambda q: h(q) ** 2 * b.pdf(q), 0, 1, limit=200)[0]
    return m1, (m2 - m1 ** 2) / (m1 * (1 - m1)) / rho

def mom(x, n, H):
    num = ((x - n * H) ** 2 - n * H * (1 - H)).sum(); den = (n * H * (1 - H) * (n - 1)).sum()
    return num / den

for r in ('0.008', '0.016'):
    for nc in (3, 5):
        rows = []
        for s in range(951, 971):
            tr = {t['mutation_id']: (float(t['true_ccf']), '1' if t['allele']=='A' else '2') for t in csv.DictReader(open(base.format(r, nc, s) + 'truth.tsv'), delimiter='\t')}
            for d in csv.DictReader(open(base.format(r, nc, s) + 'data_hp.tsv'), delimiter='\t'):
                cf, h = tr[d['mutation_id']]
                if d['snv_hp'] != 'NA': assert d['snv_hp'][-1] == h
                rows.append((cf, int(d['alt_hp' + h]), int(d['alt_hp' + h]) + int(d['ref_hp' + h]),
                             int(d['alt_counts']), int(d['alt_counts']) + int(d['ref_counts'])))
        A = np.array(rows, float); c, x, n, X, N = A.T
        rho = float(r)
        print(f'## site_rho {r}  {nc} clone  (SNV {len(A)})')
        print('CCF_bin\tN(hdepth>=10)\thVAF_rho/site_rho\ttheory\tmean_hVAF-CCF\ttheory_bias\ttotal_rho/site_rho')
        for lo, hi in bins:
            sel = (c >= lo) & (c < hi) & (n >= 10)
            if sel.sum() < 30: continue
            cc = c[sel]
            eh = mom(x[sel], n[sel], cc) / rho
            et = mom(X[sel], N[sel], cc / 2) / rho
            th = [theo(min(v, 0.995), rho) for v in cc[::max(1, len(cc) // 200)]]
            print(f'{lo}-{hi}\t{sel.sum()}\t{eh:.2f}\t{np.mean([t[1] for t in th]):.2f}\t{(x[sel]/n[sel]).mean()-cc.mean():+.4f}\t{np.mean([t[0] for t in th])-cc[::max(1, len(cc) // 200)].clip(max=.995).mean():+.4f}\t{et:.2f}')
        mid = (c > .1) & (c < .9) & (n >= 10)
        print(f'mid 0.1-0.9: hVAF {mom(x[mid], n[mid], c[mid])/rho:.2f}  total {mom(X[mid], N[mid], c[mid]/2)/rho:.2f}')
        mid = (c > 0) & (c < 1) & (n >= 10)
        print(f'all CCF<1: hVAF {mom(x[mid], n[mid], c[mid])/rho:.2f}')
