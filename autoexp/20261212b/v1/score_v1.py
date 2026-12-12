"""Score V1 (callable, alt>=2): arms hpp and orc, majority over haploclone seeds 1-3, paired vs the uncallable baseline / M1 oracle.
usage: python3 v1/score_v1.py > v1/score.txt"""
import sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
from score_arm import load, maj, L, B, BASE, p2
N = '/bip8_disk/boyu114/autoexp_20261212b_data'
R = {'base': load(BASE), 'm1_oracle': load({h: f'{N}/m1/h{h}/s{{}}' for h in (1, 2, 3)}),
     'v1_hpp': load({h: f'{N}/v1/hpp/h{h}/s{{}}' for h in (1, 2, 3)}), 'v1_orc': load({h: f'{N}/v1/orc/h{h}/s{{}}' for h in (1, 2, 3)})}
for k, A in R.items():
    print(f'{k:10}', ' | '.join(f"{m} lin {sum(maj(A,s,m) for s in L)} br {sum(maj(A,s,m) for s in B)} all {sum(maj(A,s,m) for s in L+B)}" for m in ('k', 'o2o', 'exact')))
for a, b in (('v1_hpp', 'base'), ('v1_orc', 'm1_oracle'), ('v1_orc', 'v1_hpp')):
    up = [s for s in L+B if maj(R[a], s, 'exact') > maj(R[b], s, 'exact')]; dn = [s for s in L+B if maj(R[a], s, 'exact') < maj(R[b], s, 'exact')]
    print(f'{a} vs {b}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g} up {up} down {dn}')
print('true K after filter:', {s: R['v1_hpp'][1][s]['kt'] for s in L+B if R['v1_hpp'][1][s]['kt'] != 3})
