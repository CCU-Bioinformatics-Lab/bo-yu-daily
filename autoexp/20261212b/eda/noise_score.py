"""Baseline noise: exact / o2o / K for the hpp arm under haploclone seeds 1 (feature check 2), 2, 3. usage: python3 noise_score.py > noise.txt"""
import sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
dirs = {1: '/bip8_disk/boyu114/feature_eval_20261212_data/pairs/s{}', 2: '/bip8_disk/boyu114/autoexp_20261212b_data/noise/h2/s{}', 3: '/bip8_disk/boyu114/autoexp_20261212b_data/noise/h3/s{}'}
res = {h: {s: score(d.format(s), 'hpp') for s in L + B} for h, d in dirs.items()}
for h in dirs:
    print(f'hseed {h}: ' + ' | '.join(f"{m} lin {sum(res[h][s][m] for s in L)} br {sum(res[h][s][m] for s in B)} all {sum(res[h][s][m] for s in L+B)}" for m in ('k', 'o2o', 'exact')))
flip = [s for s in L + B if len({res[h][s]['exact'] for h in dirs}) > 1]
print('trees whose exact flips across seeds:', len(flip), flip)
print('exact in all 3 seeds:', sum(all(res[h][s]['exact'] for h in dirs) for s in L + B))
