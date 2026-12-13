"""Score cis arms (seeds 5001-5040, K=3): per haploclone seed (1/4/5) and majority (>=2 of 3, per metric) of K right,
one-to-one, exact; mean inferred K; paired McNemar vs a reference arm. usage: python3 score_cis.py > score.txt"""
import sys, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score, p2
C = '/bip8_disk/boyu114/autoexp_20261213b_data/cis'
import os
ARMS = [a for a in ['uni', 'ind', 'shr', 'ind_col', 'shr_col', 'ind30', 'shr30', 'ind30_col', 'shr30_col'] if os.path.exists(f'{C}/{a}/s5040/base_h5_map.nwk')]; S = range(5001, 5041); H = (1, 4, 5)
R = {a: {s: [score(f'{C}/{a}/s{s}', f'base_h{h}') for h in H] for s in S} for a in ARMS}
maj = lambda a, s, m: int(sum(x[m] for x in R[a][s]) >= 2)
print(f'trees {len(S)} (K=3), haploclone seeds {H}; majority = >=2 of 3 per metric')
print('arm\tK_right\tone2one\texact\texact_h1/h4/h5\tmean_inferred_K\tover/under-split runs (of 120)\tmean ARI')
for a in ARMS:
    ki = [x['ki'] for s in S for x in R[a][s]]
    print(f"{a}\t{sum(maj(a, s, 'k') for s in S)}\t{sum(maj(a, s, 'o2o') for s in S)}\t{sum(maj(a, s, 'exact') for s in S)}\t"
          + '/'.join(str(sum(R[a][s][i]['exact'] for s in S)) for i in range(3))
          + f"\t{sum(ki) / len(ki):.2f}\t{sum(k > 3 for k in ki)}/{sum(k < 3 for k in ki)}\t{sum(x['ari'] for s in S for x in R[a][s]) / 120:.3f}")
for a, b in (('ind', 'uni'), ('shr', 'uni'), ('ind', 'shr'), ('shr_col', 'shr'), ('ind_col', 'ind'), ('shr_col', 'uni'), ('ind30', 'uni'), ('shr30', 'uni'), ('ind30', 'shr30'), ('shr30_col', 'shr30'), ('ind30_col', 'ind30')):
    if a not in ARMS or b not in ARMS: continue
    for m in ('exact', 'k'):
        x = sum(maj(a, s, m) > maj(b, s, m) for s in S); y = sum(maj(a, s, m) < maj(b, s, m) for s in S)
        print(f'{a} vs {b} {m}: {x}:{y} p {p2(x, y):.2g}')
print('per tree inferred K (h1,h4,h5)', ' | '.join(ARMS))
for s in S: print(s, ' | '.join(','.join(str(x['ki']) for x in R[a][s]) for a in ARMS))
