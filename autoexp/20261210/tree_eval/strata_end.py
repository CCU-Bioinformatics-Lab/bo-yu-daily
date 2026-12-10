#!/usr/bin/env python3
"""Per-stratum TVD for one dataset, 3-seed pooled. usage: strata.py <score_subdir> <dataset>"""
import csv, collections, sys
sub, ds = sys.argv[1], sys.argv[2]; E = sys.argv[4] if len(sys.argv) > 4 else '0'
D = '/bip8_disk/boyu114/autoexp_20261210_data/sim'; P = (sys.argv[3] if len(sys.argv) > 3 else 'base')
for stat in ('S1', 'S2'):
    tot = collections.defaultdict(collections.Counter)
    for s in (1, 2, 3):
        for r in csv.DictReader(open(f'{D}/{P}_s{s}/{sub}/detail_{ds}.tsv'), delimiter='\t'):
            if r['stat'] == stat and r['end'] in ('real', E) and (r['end'] != 'real' or s == 1):
                tot[(r['end'], r['stratum'])][r['category']] += int(r['count'])
    out = []
    for k in ('3', '4', '5', '6+'):
        a, b = tot[('real', k)], tot[(E, k)]
        sa, sb = sum(a.values()) or 1, sum(b.values()) or 1
        t = 0.5 * sum(abs(a[x] / sa - b[x] / sb) for x in set(a) | set(b))
        out.append(f'{k}:{t:.2f}')
    print(stat, ' '.join(out))
