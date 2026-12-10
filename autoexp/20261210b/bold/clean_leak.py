"""Probe 8: input pre-processing upper bound for 'site-level ref component' (no haploclone change).
v2 (purity-relative): p = tumour_content. For each SNV with carried HP h and hVAF_h >= THR*p (trunk-like), cap ref_h at
the trunk expectation from normal cells, round(alt_h*(1-p)/p); remove the excess from ref_counts too. usage: clean_leak.py <in_data_hp.tsv> <out_data_hp.tsv>"""
import csv, sys, os
THR = float(os.environ.get('THR', '0.85'))
r = csv.DictReader(open(sys.argv[1]), delimiter='\t'); w = csv.DictWriter(open(sys.argv[2], 'w'), r.fieldnames, delimiter='\t', lineterminator='\n')
w.writeheader(); n = c = 0
for x in r:
    n += 1; h = x['snv_hp']
    if h in ('HP1', 'HP2'):
        k = h[-1]; a, rf = int(x[f'alt_hp{k}']), int(x[f'ref_hp{k}'])
        p = float(x['tumour_content']); cap = round(a * (1 - p) / p)
        if rf > cap and a + rf > 0 and a / (a + rf) >= THR * p:
            x['ref_counts'] = str(int(x['ref_counts']) - (rf - cap)); x[f'ref_hp{k}'] = str(cap); c += 1
    w.writerow(x)
print(f'{sys.argv[1]}: cleaned {c}/{n}', file=sys.stderr)
