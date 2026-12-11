"""C2 identifiability (autoexp 20261211c): per tree, (a) VAF clustering separates siblings C2/C3: majority clusters differ
(cluster files from H8 / H9); (b) pair evidence: cross pairs (one C2 SNV, one C3 SNV, same HP) with n11 == 0, n10 >= 1, n01 >= 1
('SIB') vs the same pattern among within-C2 pairs (false-positive control). Detect = binomial test of cross SIB count vs
rate e from within pairs (p < 0.01) and >= 2 cross SIB pairs.
usage: c2_eval.py IN_DIR CLUSTERS_H8 CLUSTERS_H9 -> one line"""
import csv, sys, collections
from scipy.stats import binom
I, h8, h9 = sys.argv[1:4]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
def sep(f):
    cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
    maj = {}
    for k in ('2', '3'):
        c = collections.Counter(cl[m] for m in cl if tc.get(m) == k)
        maj[k] = c.most_common(1)[0][0] if c else None
    return int(maj['2'] != maj['3'])
cs = ws = cn = wn = 0
for r in tsv(f'{I}/pairs.tsv'):
    a, b = tc.get(r['mutation_i']), tc.get(r['mutation_j'])
    n11, n10, n01 = int(r['n11']), int(r['n10']), int(r['n01'])
    if n10 + n01 + n11 == 0: continue
    s = n11 == 0 and n10 >= 1 and n01 >= 1
    if {a, b} == {'2', '3'}: cn += 1; cs += s
    elif a == b and a in ('1', '2', '3', '4'): wn += 1; ws += s
e = (ws + 0.5) / (wn + 1)
p = binom.sf(cs - 1, cn, e) if cn else 1.0
print(f'{sep(h8)}\t{sep(h9)}\t{cn}\t{cs}\t{wn}\t{ws}\t{e:.4f}\t{p:.3g}\t{int(cs >= 2 and p < 0.01)}')
