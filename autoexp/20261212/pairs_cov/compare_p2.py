#!/usr/bin/env python3
"""P2 paired comparison vs Q8: compare_p2.py <feature P8|P8e> <offs e.g. 1000 or 1100,1200>. Reports one2one, kright, c_one2one;
tree x cell units (McNemar exact) and designs (sign test, summed over the 4 cells); 3-clone (seed 1-10) one2one separately."""
import subprocess, sys
from math import comb
C = '/bip8_disk/boyu114/main_work/autoexp/20261212'; G = '/bip8_disk/boyu114/pairs_cov_20261212_data/grid'
F = sys.argv[1]; offs = sys.argv[2].split(',')
def sc(W, F):
    o = subprocess.run(['python3', f'{C}/score_cl.py', W, F], capture_output=True, text=True).stdout.splitlines()
    h = o[0].split('\t'); return {l.split('\t')[0]: dict(zip(h, l.split('\t'))) for l in o[1:] if not l.startswith('#')}
def p2(a, b):
    m = a + b; k = min(a, b); return 1.0 if m == 0 else min(1.0, 2 * sum(comb(m, i) for i in range(k + 1)) / 2 ** m)
cells = ['e_c100_p0.7', 'e_c100_p0.9', 'e_c40_p0.7', 'e_c40_p0.9']
S = {(o, c): (sc(f'{G}/{c}_o{o}', F), sc(f'{G}/{c}_o{o}', 'Q8')) for o in offs for c in cells}
for met in ('one2one', 'kright', 'c_one2one'):
    ta = tb = ao = bo = t3a = t3b = 0; per = {}; cellstr = []
    for (o, c), (a, b) in S.items():
        ca = cb = 0
        for s in a:
            if s not in b: continue
            x, y = int(a[s][met]), int(b[s][met]); ta += x; tb += y; ca += x; cb += y; ao += x > y; bo += y > x
            if int(s) - int(o) <= 10: t3a += x; t3b += y
            d = per.setdefault(s, [0, 0]); d[0] += x; d[1] += y
        cellstr.append(f'{c[2:]}_o{o} {ca}:{cb}')
    da = sum(v[0] > v[1] for v in per.values()); db = sum(v[1] > v[0] for v in per.values())
    print(f'{F} vs Q8 {met} offs {",".join(offs)}: {ta} vs {tb} | units {ao}:{bo} p {p2(ao, bo):.2g} | designs {da}:{db} p {p2(da, db):.2g} | 3-clone {t3a} vs {t3b}')
    if met == 'one2one': print('   cells', '; '.join(cellstr))
