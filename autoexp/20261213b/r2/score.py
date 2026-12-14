"""R2: arms base/m4/m9 at 20/36/111 kb on R1 data; majority exact (>=2 of seeds 1/4/5); paired McNemar vs base. usage: python3 score.py"""
import sys, os; sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score, p2
D = '/bip8_disk/boyu114/autoexp_20261213b_data/r1'
L = [1,2,3,4,10,11,13,14,15,16,17,20,21,23,24,25,27,28,29,30,31,33,37,38,39]; B = [5,6,7,8,9,12,18,19,22,26,32,34,35,36,41,42,45,47,51,60,63,71,72,75,77]
for Lk in (20, 36, 111):
    M = {}
    for a in ('base', 'm4', 'm9'):
        R = {h: {s: score(f'{D}/L{Lk}/s{s}', f'{a}_h{h}') for s in L + B if os.path.exists(f'{D}/L{Lk}/s{s}/{a}_h{h}_map.nwk')} for h in (1, 4, 5)}
        M[a] = {m: {s: int(sum(R[h][s][m] for h in R) >= 2) for s in L + B} for m in ('k', 'o2o', 'exact')}
        ki = [R[1][s]['ki'] for s in L + B]
        print(f'L{Lk} {a:4} n={len(R[1])}', ' '.join(f"{m} {sum(M[a][m].values())}" for m in M[a]), f"lin {sum(M[a]['exact'][s] for s in L)} br {sum(M[a]['exact'][s] for s in B)}", 'K dist h1', {k: ki.count(k) for k in sorted(set(ki))})
    for a in ('m4', 'm9'):
        for m in ('exact', 'k'):
            up = [s for s in L+B if M[a][m][s] > M['base'][m][s]]; dn = [s for s in L+B if M[a][m][s] < M['base'][m][s]]
            print(f'   {a} vs base {m}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g} up {up} down {dn}')
