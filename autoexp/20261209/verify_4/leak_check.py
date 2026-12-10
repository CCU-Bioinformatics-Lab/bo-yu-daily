"""Check diplosim --hp-ref-leak: pooled own-HP alt fraction / true h by h bin (expect 1-eps), counts consistency.
Usage: python3 leak_check.py EPS SIMDIR [SIMDIR ...]"""
import csv, sys, collections
eps = float(sys.argv[1]); bins = [(0, 0.2), (0.2, 0.5), (0.5, 0.99), (0.99, 1.0001)]
acc = collections.defaultdict(lambda: [0.0, 0.0, 0]); bad = hmis = n = 0
for D in sys.argv[2:]:
    props = {r['Clone']: float(r['Proportion']) for r in csv.DictReader(open(f'{D}/diplosim_cloneprops.tsv'), delimiter='\t')}
    g = collections.defaultdict(dict)
    for r in csv.DictReader(open(f'{D}/truth/genotypes.tsv'), delimiter='\t'):
        g[int(r['VAR_POS'])][r['CLONE']] = (int(r['A']), int(r['B']), int(r['MUT']))
    for r in csv.DictReader(open(f'{D}/diplosim.tsv'), delimiter='\t'):
        n += 1
        a1, a2, r1, r2 = (int(r[k]) for k in ('HP1_ALT', 'HP2_ALT', 'HP1_REF', 'HP2_REF'))
        if a1 + a2 != int(r['VAR_COUNT']) or r1 + r2 != int(r['REF_COUNT']) or a1 + a2 + r1 + r2 != int(r['DEPTH']): bad += 1
        x = r['ALLELE']; pos = int(r['VAR_POS']); fx = m = 0.0
        for c, p in props.items():
            A, B, M = g[pos].get(c, (1, 1, 0)); fx += p * (A if x == 'A' else B); m += p * M
        if fx <= 0 or m <= 0: continue
        h = m / fx; a = a1 if x == 'A' else a2; d = a + (r1 if x == 'A' else r2)
        if (x == 'A' and a2) or (x == 'B' and a1): hmis += 1
        for lo, hi in bins:
            if lo <= h < hi: v = acc[(lo, hi)]; v[0] += a; v[1] += d * h; v[2] += 1
print(f'eps {eps}: SNVs {n} count-inconsistent {bad} alt-on-other-HP {hmis}')
for k in bins:
    v = acc[k]
    if v[1] > 0: print(f'  h in [{k[0]},{k[1]}): n {v[2]}  sum(alt)/sum(d*h) {v[0]/v[1]:.4f}  (expect {1-eps:.4f})')
