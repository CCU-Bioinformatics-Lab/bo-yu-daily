"""Paired comparison (PROTOCOL): per tree, oracle_ok (k_pre == k_oracle) and pure subclones; McNemar exact p (trees) and
sign test on per-tree pure counts. Also seed-group SD of the oracle_ok rate. usage: paired.py <gridF dir> <A> <B> <cn> <offs comma>"""
import csv, sys, os, functools, statistics
from math import comb
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261208b'); os.chdir('/bip8_disk/boyu114/main_work')
from score_clusters import k_oracle
G, A, B, cn, offs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], [int(x) for x in sys.argv[5].split(',')]
def binom_p(k, n):
    if n == 0: return 1.0
    k = min(k, n - k); return min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
b = c = pw = pl = 0; n = 0; rate = {A: [], B: []}
for O in offs:
    ok = {A: [], B: []}
    for p in ['0.3', '0.5', '0.7', '0.9']:
        W = f'{G}/{cn}_p{p}_o{O}'
        S = {F: {r['seed']: r for r in csv.DictReader(open(f'{W}/{F}/score.tsv'), delimiter='\t')} for F in (A, B)}
        for s in S[A]:
            ra, rb = S[A][s], S[B].get(s)
            if rb is None or 'NA' in (ra['k_pre'], rb['k_pre']): continue
            ko = None if cn.startswith('cnwgd') else k_oracle(f'{W}/in', int(s))
            oa = ko is not None and int(ra['k_pre']) == ko; ob = ko is not None and int(rb['k_pre']) == ko
            ok[A].append(oa); ok[B].append(ob); n += 1
            b += oa and not ob; c += ob and not oa
            pa = sum(int(ra[f'pure_{x}']) for x in ['lt0.2', '0.2-0.5', '0.5-0.8', 'ge0.8'])
            pb = sum(int(rb[f'pure_{x}']) for x in ['lt0.2', '0.2-0.5', '0.5-0.8', 'ge0.8'])
            pw += pb > pa; pl += pb < pa
    for F in (A, B): rate[F].append(sum(ok[F]) / max(len(ok[F]), 1))
print(f'{cn} {B} vs {A}: trees {n}  oracle_ok {A}-only {b} {B}-only {c}  diff {c-b} ({(c-b)/n:.3f})  McNemar p {binom_p(b, b+c):.2g} | '
      f'trees with more pure subclones {B} {pw} vs {A} {pl}  sign p {binom_p(pl, pw+pl):.2g} | seed-group rates {A} {[round(x,2) for x in rate[A]]} {B} {[round(x,2) for x in rate[B]]}')
