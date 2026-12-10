"""Verify diplosim --hp-rho outputs: count consistency, exact expected hVAF h=m/f_x from truth
genotypes, method-of-moments effective rho of own-HP alt by h bin.
Usage: python3 hp_rho_check.py SIMDIR [SIMDIR ...]"""
import csv, sys, collections
import numpy as np
bins = [(0, 0.2), (0.2, 0.5), (0.5, 0.99), (0.99, 1.0001)]
acc = collections.defaultdict(lambda: [0.0, 0.0, 0])
bad = 0; n = 0; hmis = 0
for D in sys.argv[1:]:
    props = {r['Clone']: float(r['Proportion']) for r in csv.DictReader(open(f'{D}/diplosim_cloneprops.tsv'), delimiter='\t')}
    g = collections.defaultdict(dict)
    for r in csv.DictReader(open(f'{D}/truth/genotypes.tsv'), delimiter='\t'):
        g[int(r['VAR_POS'])][r['CLONE']] = (int(r['A']), int(r['B']), int(r['MUT']))
    for r in csv.DictReader(open(f'{D}/diplosim.tsv'), delimiter='\t'):
        n += 1
        a1, a2, r1, r2 = (int(r[k]) for k in ('HP1_ALT', 'HP2_ALT', 'HP1_REF', 'HP2_REF'))
        if a1 + a2 != int(r['VAR_COUNT']) or r1 + r2 != int(r['REF_COUNT']) or a1 + a2 + r1 + r2 != int(r['DEPTH']):
            bad += 1
        x = r['ALLELE']; pos = int(r['VAR_POS'])
        fx = m = 0.0
        for c, p in props.items():
            A, B, M = g[pos].get(c, (1, 1, 0))
            fx += p * (A if x == 'A' else B); m += p * M
        if fx <= 0 or m <= 0: continue
        h = m / fx
        a = a1 if x == 'A' else a2; d = a + (r1 if x == 'A' else r2)
        if (x == 'A' and a2) or (x == 'B' and a1): hmis += 1
        if d < 2: continue
        for lo, hi in bins:
            if lo <= h < hi:
                v = acc[(lo, hi)]; v[0] += (a - d * h) ** 2 - d * h * (1 - h); v[1] += d * (d - 1) * h * (1 - h); v[2] += 1
print(f'SNVs {n}  count-inconsistent {bad}  alt on other HP {hmis}')
for k in bins:
    v = acc[k]
    print(f'h in [{k[0]},{k[1]}): n {v[2]}  rho_eff {v[0]/v[1]:.4f}' if v[1] > 0 else f'h in {k}: n {v[2]} (h=1, no variance)')
