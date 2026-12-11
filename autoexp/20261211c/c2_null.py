"""C2 null control: same detect statistic as c2_eval.py, but 'cross' pairs are between two random halves (hash of mutation
id) of ONE clone (trunk C1, or C2), i.e. no second clone exists -> false-positive rate of the detection rule.
usage: c2_null.py IN_DIR CLONE -> detect (0/1) cross_pairs cross_sib"""
import csv, sys, zlib
from scipy.stats import binom
I, K = sys.argv[1], sys.argv[2]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
half = lambda m: zlib.crc32(m.encode()) % 2
cs = ws = cn = wn = 0
for r in tsv(f'{I}/pairs.tsv'):
    a, b = r['mutation_i'], r['mutation_j']; ca, cb = tc.get(a), tc.get(b)
    n11, n10, n01 = int(r['n11']), int(r['n10']), int(r['n01'])
    if n10 + n01 + n11 == 0: continue
    s = n11 == 0 and n10 >= 1 and n01 >= 1
    if ca == cb == K and half(a) != half(b): cn += 1; cs += s
    elif ca == cb and ca != K: wn += 1; ws += s
e = (ws + 0.5) / (wn + 1); p = binom.sf(cs - 1, cn, e) if cn else 1.0
print(f'{int(cs >= 2 and p < 0.01)}\t{cn}\t{cs}')
