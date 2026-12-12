#!/usr/bin/env python3
"""Paired comparison (autoexp 20261212): compare.py A B off1[,off2..] [metric one2one|c_one2one|kright]
Runs score_cl.py per cell (4 cells) for features A and B, pairs by (cell, seed), McNemar exact p; also per-design count
(designs correct in >= as many cells)."""
import subprocess, sys
from math import comb
C = '/bip8_disk/boyu114/main_work/autoexp/20261212'; G = '/bip8_disk/boyu114/autoexp_20261212_data/grid'
A, B, offs = sys.argv[1], sys.argv[2], sys.argv[3].split(','); met = sys.argv[4] if len(sys.argv) > 4 else 'one2one'
cells = ['e_c100_p0.7', 'e_c100_p0.9', 'e_c40_p0.7', 'e_c40_p0.9']
def sc(W, F):
    out = subprocess.run(['python3', f'{C}/score_cl.py', W, F], capture_output=True, text=True).stdout.splitlines()
    h = out[0].split('\t'); return {l.split('\t')[0]: dict(zip(h, l.split('\t'))) for l in out[1:] if not l.startswith('#')}
na = nb = ao = bo = n = 0; per = {}
for o in offs:
    for c in cells:
        W = f'{G}/{c}_o{o}'; a = sc(W, A); b = sc(W, B)
        for s in a:
            if s not in b: continue
            x, y = int(a[s][met]), int(b[s][met]); n += 1; na += x; nb += y; ao += x > y; bo += y > x
            d = per.setdefault(s, [0, 0]); d[0] += x; d[1] += y
k = min(ao, bo); m = ao + bo; p = 1.0 if m == 0 else min(1.0, 2 * sum(comb(m, i) for i in range(k + 1)) / 2 ** m)
da = sum(v[0] > v[1] for v in per.values()); db = sum(v[1] > v[0] for v in per.values())
print(f'{met} offs {sys.argv[3]} units {n}: {A} {na} {B} {nb} | {A}-only {ao} {B}-only {bo} McNemar p {p:.2g} | designs {A}>{B} {da} {B}>{A} {db}')
