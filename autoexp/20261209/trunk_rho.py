"""Attempt 13: rho from the trunk. Clusters whose rate (haploclone log, haplotype VAF) > 0.9 are pooled as
the trunk; dispersion of own-HP alt counts (1-copy HP, depth >= 15) around the pooled hVAF gives
rho = (D - 1) / (mean depth - 1), floored at 0. Prints rho.
Usage: python3 trunk_rho.py data_hp.tsv precluster.tsv haploclone.log"""
import csv, re, sys
import numpy as np
rates = [float(x) for x in re.search(r'haplotype VAF \[([^\]]*)\]', open(sys.argv[3]).read()).group(1).split(',')]
trunk = {str(i) for i, r in enumerate(rates) if r > 0.9}
cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}
a, d = [], []
for r in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    if r['snv_hp'] not in ('HP1', 'HP2') or cl.get(r['mutation_id']) not in trunk: continue
    h = r['snv_hp'][-1]
    if abs(float(r['cn_hp' + h]) - 1) > 0.05: continue
    x, n = int(r['alt_hp' + h]), int(r['alt_hp' + h]) + int(r['ref_hp' + h])
    if n >= 15: a.append(x); d.append(n)
a, d = np.array(a, float), np.array(d, float)
if len(a) < 30: print(0.0); sys.exit()
p = min(a.sum() / d.sum(), 0.9995)
D = ((a - d * p) ** 2 / (d * p * (1 - p))).mean()
print(round(max((D - 1) / (d.mean() - 1), 0.0), 5))
