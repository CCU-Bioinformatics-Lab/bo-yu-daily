#!/usr/bin/env python3
"""Read-length tail probe: co-occurrence (n_both / mean depth) by 5-kb bins up to 60 kb from bulk_tail pairs;
compare with the fixed-length and gamma predictions fitted on 0-10 kb (LOG 15:33; verify_6)."""
import csv, glob, random, bisect, sys, collections
W = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk_tail/run/'
rng = random.Random(1); n = 20000
def frac_gamma(a, L, d):
    z = sorted(rng.gammavariate(a, L / a) for _ in range(n)); return sum(max(0, x - d) for x in z) / n / L
fits = {'HCC1395': [('fixed', 10000), ('gamma', 5, 8400)], 'H2009': [('fixed', 22000), ('gamma', 2, 20000), ('gamma', 1.5, 18500)]}
for line in ('HCC1395', 'H2009'):
    dep = {}
    for f in glob.glob(W + line + '/chr*.snv.tsv'):
        for r in csv.reader(open(f), delimiter='\t'):  # headerless: chrom, pos, ref, alt, depth, ...
            dep[(r[0], r[1])] = int(r[4])
    b = collections.defaultdict(list)
    for f in glob.glob(W + line + '/chr*.pairs.tsv'):
        for r in csv.reader(open(f), delimiter='\t'):  # chrom, pos1, pos2, n_both, ...
            a, c = dep.get((r[0], r[1])), dep.get((r[0], r[2]))
            if not a or not c: continue
            d = int(r[2]) - int(r[1]); b[d // 5000].append(int(r[3]) / ((a + c) / 2))
    print(line, 'real', ' '.join(f'{k*5}-{k*5+5}kb:{sum(v)/len(v):.3f}' for k, v in sorted(b.items()) if len(v) >= 30))
    for fit in fits[line]:
        if fit[0] == 'fixed':
            L = fit[1]; pred = [max(0, (L - (k * 5000 + 2500)) / L) * 0.96 for k in range(12)]
        else:
            pred = [frac_gamma(fit[1], fit[2], k * 5000 + 2500) * 0.96 for k in range(12)]
        print('   ', fit, ' '.join(f'{p:.3f}' for p in pred))
