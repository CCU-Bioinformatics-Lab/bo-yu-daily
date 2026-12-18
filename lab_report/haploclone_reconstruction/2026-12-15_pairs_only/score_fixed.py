"""Same HP clustering, different tree evidence (2026-12-15): fvaf (total VAF), fhp (haplotype VAF), fpair (read pairs, weight 100).
haploclone seed 1; also the shared clustering's one-to-one count (= ceiling for exact). usage: python3 score_fixed.py > summary_fixed.txt"""
import sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score, p2
O = '/bip8_disk/boyu114/feature_eval_20261212_data/pairsonly_20261215/fixed'
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
A = ('fvaf', 'fhp', 'fpair')
R = {a: {s: score(f'{O}/s{s}', a) for s in L + B} for a in A}
for a in A:
    print(f'{a:6s}', ' '.join(f"{k} lin {sum(R[a][s][k] for s in L)} br {sum(R[a][s][k] for s in B)} all {sum(R[a][s][k] for s in L + B)}"
                               for k in ('k', 'o2o', 'exact')))
for x, y in (('fhp', 'fvaf'), ('fpair', 'fvaf'), ('fpair', 'fhp')):
    up = [s for s in L + B if R[x][s]['exact'] > R[y][s]['exact']]; dn = [s for s in L + B if R[x][s]['exact'] < R[y][s]['exact']]
    print(f'exact {x} vs {y}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g}  {x}-only {up}  {y}-only {dn}')
