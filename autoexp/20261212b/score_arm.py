"""Score an arm over the 50 tuning trees x haploclone seeds: per-seed totals and majority vote (exact in >=2 of 3), paired vs baseline.
usage: python3 score_arm.py <arm root with h1 h2 h3> [baseline root; default = noise dirs + feature check 2 for seed 1]"""
import sys, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score, p2
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
BASE = {1: '/bip8_disk/boyu114/feature_eval_20261212_data/pairs/s{}', 2: '/bip8_disk/boyu114/autoexp_20261212b_data/noise/h2/s{}', 3: '/bip8_disk/boyu114/autoexp_20261212b_data/noise/h3/s{}'}
def load(dirs, arm='hpp'):
    return {h: {s: score(d.format(s), arm) for s in L + B} for h, d in dirs.items()}
def maj(res, s, m): return int(sum(res[h][s][m] for h in res) >= 2)
if __name__ == '__main__':
    root = sys.argv[1]
    A = load({h: f'{root}/h{h}/s{{}}' for h in (1, 2, 3)}); Z = load(BASE)
    for name, R in (('base', Z), ('arm', A)):
        print(name, ' '.join(f"h{h}:exact {sum(R[h][s]['exact'] for s in L+B)}" for h in R),
              '| majority', ' '.join(f"{m} lin {sum(maj(R,s,m) for s in L)} br {sum(maj(R,s,m) for s in B)} all {sum(maj(R,s,m) for s in L+B)}" for m in ('k', 'o2o', 'exact')))
    up = [s for s in L + B if maj(A, s, 'exact') > maj(Z, s, 'exact')]; dn = [s for s in L + B if maj(A, s, 'exact') < maj(Z, s, 'exact')]
    print(f'exact majority arm vs base {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g}  up {up}  down {dn}')
    print('still wrong (arm majority):', [(s, A[1][s]['ki'], A[1][s]['kt'], 'o2o' if A[1][s]['o2o'] else '-') for s in L + B if not maj(A, s, 'exact')])
