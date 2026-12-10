"""Depth dispersion per line: normal-sample depth at 100k germline hets (no tumour CN), and tumour depth at balanced
truth SNVs. Reports CV and the NB shape k implied after removing Poisson: var/mean^2 - 1/mean = 1/k.
usage: depth_disp.py"""
import gzip, csv, statistics as st
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'; Q = '/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/'
L = {'HCC1395': P, 'H2009': P, 'HCC1937': P, 'H1437': P, 'HCC1954': P, 'COLO829': Q, 'HG008': Q}
def k_of(x):
    x = [v for v in x if v > 0]; m = st.mean(x); med = st.median(x)
    x = [v for v in x if v < 3 * med]  # drop extreme pileups
    m = st.mean(x); v = st.pvariance(x); e = v / m ** 2 - 1 / m
    return m, (v ** 0.5) / m, (1 / e if e > 0 else float('inf'))
print('line\tnormal_mean\tnormal_CV\tnormal_k\ttumour_bal_mean\ttumour_bal_CV\ttumour_bal_k')
for l, d in L.items():
    try:
        nd = [int(r['normal_depth']) for r in csv.DictReader(gzip.open(d + l + '.germline_normal.tsv.gz', 'rt'), delimiter='\t')]
    except FileNotFoundError:
        nd = []
    td = []
    for r in csv.DictReader(gzip.open(d + l + '.snv.tsv.gz', 'rt'), delimiter='\t'):
        h1, h2 = float(r['loc_hp1'] or 0), float(r['loc_hp2'] or 0)
        if h1 + h2 >= 50 and 0.4 <= h1 / (h1 + h2) <= 0.6: td.append(int(r['depth']))
    a = k_of(nd) if nd else (float('nan'),) * 3; b = k_of(td)
    print(f'{l}\t{a[0]:.1f}\t{a[1]:.3f}\t{a[2]:.1f}\t{b[0]:.1f}\t{b[1]:.3f}\t{b[2]:.1f}')
