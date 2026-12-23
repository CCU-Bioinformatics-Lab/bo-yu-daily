"""How lucky was tree 4? Binomial check of its parent-only (10) reads, and the chance of >= k such reads for a pair in either tree. usage: python3 luck.py > luck.txt"""
from scipy.stats import binom
import lib
for s, p, c in ((4, '5', '3'), (28, '5', '1')):
    cc = {r['clone']: float(r['true_ccf']) for r in lib.tsv(f'{lib.OLD}/q0/s{s}/in/truth_tree.tsv')}; g = cc[p] - cc[c]; X = [x[2] for q in range(5) for x in lib.cross(f'{lib.OLD}/q{q}/s{s}', p, c)]
    n = sum(map(sum, X)); k = sum(x[1] for x in X); print(f'tree {s}: P(a spanning read is 10) = CCF gap = {g:.4f}; spanning reads {n}, 10 reads {k}, expected {n * g:.1f}, P(>= {k}) = {binom.sf(k - 1, n, g) if n else 1:.3f}')
    print('   one pair, 9 spanning reads: P(0) %.2f P(1) %.2f P(>=2) %.2f P(>=3) %.2f' % (binom.pmf(0, 9, g), binom.pmf(1, 9, g), binom.sf(1, 9, g), binom.sf(2, 9, g)))
