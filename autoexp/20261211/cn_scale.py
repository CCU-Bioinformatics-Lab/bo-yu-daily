"""Attempt 1 (autoexp 20261211): ploidy-normalise haplotype copy numbers before HP pre-clustering.
base = most common min(cn_hp1, cn_hp2) over SNVs with both HPs > 0 (1 without WGD, 2 after clonal WGD);
cn' = max(1, round(c / base)) for c > 0, 0 stays 0; major/minor follow. usage: cn_scale.py IN_TSV OUT_TSV"""
import csv, sys, collections
R = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
mins = collections.Counter(min(int(r['cn_hp1']), int(r['cn_hp2'])) for r in R if int(r['cn_hp1']) > 0 and int(r['cn_hp2']) > 0)
base = mins.most_common(1)[0][0] if mins else 1
f = lambda c: 0 if c == 0 else max(1, int(c / base + 0.5))
for r in R:
    a, b = f(int(r['cn_hp1'])), f(int(r['cn_hp2']))
    r['cn_hp1'], r['cn_hp2'], r['major_cn'], r['minor_cn'] = a, b, max(a, b), min(a, b)
w = csv.DictWriter(open(sys.argv[2], 'w', newline=''), list(R[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(R)
print('base', base)
