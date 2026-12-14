"""R1: score base_h1/h4/h5 at read length 20/36/111 kb (5.3 SNV/Mb) on the 50 tuning seeds; majority exact; paired McNemar vs 20 kb.
usage: python3 score.py"""
import sys; sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score, p2
D = '/bip8_disk/boyu114/autoexp_20261213b_data/r1'
L = [1,2,3,4,10,11,13,14,15,16,17,20,21,23,24,25,27,28,29,30,31,33,37,38,39]; B = [5,6,7,8,9,12,18,19,22,26,32,34,35,36,41,42,45,47,51,60,63,71,72,75,77]
HARD = [5,22,26,35,36,45,63,77]
M = {}
for Lk in (20, 36, 111):
    R = {h: {s: score(f'{D}/L{Lk}/s{s}', f'base_h{h}') for s in L + B} for h in (1, 4, 5)}
    mj = {m: {s: int(sum(R[h][s][m] for h in R) >= 2) for s in L + B} for m in ('k', 'o2o', 'exact')}
    M[Lk] = mj
    print(f'L{Lk}kb per-seed exact', [sum(R[h][s]['exact'] for s in L+B) for h in R], '| majority', ' '.join(f"{m} {sum(mj[m].values())}" for m in mj),
          f"| exact lin {sum(mj['exact'][s] for s in L)} br {sum(mj['exact'][s] for s in B)} hard8 {sum(mj['exact'][s] for s in HARD)}")
for Lk in (36, 111):
    up = [s for s in L+B if M[Lk]['exact'][s] > M[20]['exact'][s]]; dn = [s for s in L+B if M[Lk]['exact'][s] < M[20]['exact'][s]]
    print(f'L{Lk} vs L20 exact {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g} up {up} down {dn}')
