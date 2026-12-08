"""Estimate beta-binomial overdispersion rho from germline heterozygous sites (expected VAF 0.5),
for haploclone --precluster-rho (autoexp 20261208b 嘗試 31). Independent of the clustering, so not circular.
Input: TSV with columns ref, alt (one germline het site per row, 1+1 regions only).
Usage: python3 estimate_rho_germline.py het_counts.tsv"""
import csv, sys
import numpy as np
x, d = [], []
for r in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    a, re_ = int(r['alt']), int(r['ref'])
    if a + re_ >= 20: x.append(a); d.append(a + re_)
x, d = np.array(x, float), np.array(d, float)
p = x.sum() / d.sum(); z = (x - d * p) / np.sqrt(d * p * (1 - p)); keep = np.abs(z) < 5
for name, m in (('all', np.ones_like(keep)), ('robust |z|<5', keep)):
    D = float((z[m] ** 2).mean()); print(f'{name}: n {int(m.sum())} dispersion {D:.3f} rho {(D - 1) / (d[m].mean() - 1):.4f}')
