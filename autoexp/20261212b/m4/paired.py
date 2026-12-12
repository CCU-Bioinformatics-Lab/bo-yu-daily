"""Paired majority-exact comparison of two arms within one G1 config. usage: python3 m4/paired.py cfg armA armB"""
import sys, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b/g1')
os.environ['ARMS'] = ''
sys.argv = [sys.argv[0]] + sys.argv[1:]
cfg, A, Bm = sys.argv[1:4]
import importlib.util
spec = importlib.util.spec_from_file_location('sg', '/bip8_disk/boyu114/main_work/autoexp/20261212b/g1/score_grid.py')
src = open(spec.origin).read().split('res = {}')[0]
g = {}; exec(src, g)
def maj(arm):
    return {s: {m: int(sum(g['sc'](cfg, s, arm, h)[m] for h in (1, 2, 3)) >= 2) for m in ('k', 'o2o', 'exact')} for s in g['L'] + g['B']}
a, b = maj(A), maj(Bm)
for m in ('o2o', 'exact'):
    up = [s for s in a if a[s][m] > b[s][m]]; dn = [s for s in a if a[s][m] < b[s][m]]
    print(f'{cfg} {m} {A} {sum(v[m] for v in a.values())} vs {Bm} {sum(v[m] for v in b.values())}: {len(up)}:{len(dn)} p {g["S"].p2(len(up), len(dn)):.2g} up {up} down {dn}')
