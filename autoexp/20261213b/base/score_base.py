"""Score baseline arms base_h1/h4/h5 on the 50 tuning trees: per-seed exact, majority (>=2 of 3). usage: python3 score_base.py"""
import sys; sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score
D = '/bip8_disk/boyu114/autoexp_20261213b_data/tune'
L = [1,2,3,4,10,11,13,14,15,16,17,20,21,23,24,25,27,28,29,30,31,33,37,38,39]; B = [5,6,7,8,9,12,18,19,22,26,32,34,35,36,41,42,45,47,51,60,63,71,72,75,77]
R = {h: {s: score(f'{D}/s{s}', f'base_h{h}') for s in L + B} for h in (1, 4, 5)}
for h in R: print(f'h{h}', *(f"{m} {sum(R[h][s][m] for s in L+B)}" for m in ('k','o2o','exact')), 'lin', sum(R[h][s]['exact'] for s in L), 'br', sum(R[h][s]['exact'] for s in B))
mj = {s: int(sum(R[h][s]['exact'] for h in R) >= 2) for s in L + B}
print('majority exact', sum(mj.values()), 'lin', sum(mj[s] for s in L), 'br', sum(mj[s] for s in B))
print('flip trees', [s for s in L+B if 0 < sum(R[h][s]['exact'] for h in R) < 3])
print('majority wrong:', [(s, R[1][s]['kt'], R[1][s]['ki'], 'o2o' if R[1][s]['o2o'] else '-') for s in L+B if not mj[s]])
