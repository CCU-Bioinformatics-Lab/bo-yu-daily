"""Slide 9 follow-up (2026-12-15): HP pre-clustering + tree shape from read pairs (--pair-weight 100, arm hppw) vs no HP / HP / HP+pairs (weight 1) on the same 50 trees, haploclone seed 1 only
(user 2026-12-15: run once, no 3-seed majority). Same scorer as 2026-12-12c/d.
usage: python3 score.py > summary.txt"""
import sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score, p2
F = '/bip8_disk/boyu114/feature_eval_20261212_data'; O = f'{F}/pairsonly_20261215'
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
ARMS = {'nohp': f'{F}/hp/s{{}}', 'hp': f'{F}/hp/s{{}}', 'hpp': f'{F}/pairs/s{{}}', 'hppw': f'{O}/pw100/s{{}}'}
R = {a: {s: score(d.format(s), a) for s in L + B} for a, d in ARMS.items()}
for a in ARMS:
    print(f'{a:5s}', ' '.join(f"{k} lin {sum(R[a][s][k] for s in L)} br {sum(R[a][s][k] for s in B)} all {sum(R[a][s][k] for s in L + B)}"
                              for k in ('k', 'o2o', 'exact')))
for x, y in (('hppw', 'hp'), ('hppw', 'hpp'), ('hpp', 'hp')):
    up = [s for s in L + B if R[x][s]['exact'] > R[y][s]['exact']]; dn = [s for s in L + B if R[x][s]['exact'] < R[y][s]['exact']]
    print(f'exact {x} vs {y}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g}  {x}-only {up}  {y}-only {dn}')
