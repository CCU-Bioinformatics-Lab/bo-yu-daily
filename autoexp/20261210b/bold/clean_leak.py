"""Probe 8: input pre-processing upper bound for 'site-level ref component' (no haploclone change).
For each SNV with carried HP h (snv_hp) and hVAF_h = alt_h/(alt_h+ref_h) >= THR (default 0.85): set ref_h = 0 and reduce
ref_counts by the removed reads. usage: clean_leak.py <in_data_hp.tsv> <out_data_hp.tsv>"""
import csv, sys, os
THR = float(os.environ.get('THR', '0.85'))
r = csv.DictReader(open(sys.argv[1]), delimiter='\t'); w = csv.DictWriter(open(sys.argv[2], 'w'), r.fieldnames, delimiter='\t', lineterminator='\n')
w.writeheader(); n = c = 0
for x in r:
    n += 1; h = x['snv_hp']
    if h in ('HP1', 'HP2'):
        k = h[-1]; a, rf = int(x[f'alt_hp{k}']), int(x[f'ref_hp{k}'])
        if rf > 0 and a + rf > 0 and a / (a + rf) >= THR:
            x['ref_counts'] = str(int(x['ref_counts']) - rf); x[f'ref_hp{k}'] = '0'; c += 1
    w.writerow(x)
print(f'{sys.argv[1]}: cleaned {c}/{n}', file=sys.stderr)
