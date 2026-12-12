#!/usr/bin/env python3
"""R1 paired comparison: compare_r1.py <noise> <metric> [offs]  (R vs Q8 under restart_r1/<cell>_o<off>/n<noise>/)"""
import subprocess, sys
from math import comb
C = '/bip8_disk/boyu114/main_work/autoexp/20261212'; B = '/bip8_disk/boyu114/autoexp_20261212_data/restart_r1'
n, met = sys.argv[1], sys.argv[2]; offs = (sys.argv[3] if len(sys.argv) > 3 else '1100,1200').split(',')
def sc(W, F):
    o = subprocess.run(['python3', f'{C}/score_cl.py', W, F], capture_output=True, text=True).stdout.splitlines()
    h = o[0].split('\t'); return {l.split('\t')[0]: dict(zip(h, l.split('\t'))) for l in o[1:] if not l.startswith('#')}
def p2(a, b):
    m = a + b; k = min(a, b); return 1.0 if m == 0 else min(1.0, 2 * sum(comb(m, i) for i in range(k + 1)) / 2 ** m)
ta = tb = ao = bo = 0; per = {}
for o in offs:
    for c in ['e_c100_p0.7', 'e_c100_p0.9', 'e_c40_p0.7', 'e_c40_p0.9']:
        W = f'{B}/{c}_o{o}/n{n}'; a = sc(W, sys.argv[4] if len(sys.argv) > 4 else 'R'); b = sc(W, 'Q8')
        for s in a:
            if s not in b: continue
            x, y = int(a[s][met]), int(b[s][met]); ta += x; tb += y; ao += x > y; bo += y > x
            d = per.setdefault(s, [0, 0]); d[0] += x; d[1] += y
da = sum(v[0] > v[1] for v in per.values()); db = sum(v[1] > v[0] for v in per.values())
print(f'{sys.argv[4] if len(sys.argv) > 4 else "R"} noise {n} {met} offs {",".join(offs)}: R {ta} Q8 {tb} | units {ao}:{bo} p {p2(ao, bo):.2g} | designs {da}:{db} p {p2(da, db):.2g}')
