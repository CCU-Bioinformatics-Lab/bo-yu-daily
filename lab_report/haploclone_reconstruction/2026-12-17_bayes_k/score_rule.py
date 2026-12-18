"""K right with and without the pair rule. Truth K = clones with >= 5 phased SNVs after the alt>=2 filter.
usage: python3 score_rule.py <result file: seed K_HP K_new> <pairs base dir> <run base dir>"""
import sys, csv, collections
from math import comb
res, pb, rb = sys.argv[1:4]
R = {}
for l in open(res):
    s, k0, k1 = l.split()
    tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{pb}/s{s}/in/truth.tsv'), delimiter='\t')}
    keep = [r['mutation_id'] for r in csv.DictReader(open(f'{rb}/s{s}/data_hp.alt2.tsv'), delimiter='\t') if r['snv_hp'] in ('HP1', 'HP2')]
    kt = sum(v >= 5 for v in collections.Counter(tc[m] for m in keep).values()); R[s] = (kt, int(k0), int(k1))
for i, name in ((1, 'HP clustering (min-alt 2)'), (2, '+ pair rule (frozen)')):
    print(f'{name:28s} K right {sum(r[i] == r[0] for r in R.values()):2d} | under {sum(r[i] < r[0] for r in R.values()):2d} | over {sum(r[i] > r[0] for r in R.values()):2d}  (n {len(R)})')
b = [s for s in R if R[s][2] == R[s][0] and R[s][1] != R[s][0]]; c = [s for s in R if R[s][1] == R[s][0] and R[s][2] != R[s][0]]
m = len(b) + len(c); p = min(1, 2 * sum(comb(m, i) for i in range(min(len(b), len(c)) + 1)) / 2 ** m) if m else 1
print(f'rule vs HP: {len(b)}:{len(c)} p {p:.3g}  fixed {sorted(b, key=int)} / broken {sorted(c, key=int)}')
