"""Majority over haploclone seeds 1 4 5 for G1/G2 configs. Prints per cfg x arm: k / o2o / exact / structure, and paired arm comparisons.
usage: ARMS="hpp pa orp" PAIRS="pa:hpp" python3 g1/score145.py cfg ..."""
import sys, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
import score as S
from gscore import gscore
from score_arm import L, B
N = '/bip8_disk/boyu114/autoexp_20261212b_data/g1'; SEEDS = (1, 4, 5)
ARMS = os.environ.get('ARMS', 'hpp pa orp').split(); PAIRS = [p.split(':') for p in os.environ.get('PAIRS', 'pa:hpp').split()]
def sc(cfg, s, a, h):
    W = f'{N}/{cfg}/s{s}'; d = f'{W}/sc_{a}_h{h}'; O = f'{W}/{a}/h{h}'; os.makedirs(d, exist_ok=True)
    for x, y in (('in', f'{W}/in'), ('x_map.tsv', f'{O}/map.tsv'), ('x_map.nwk', f'{O}/map.nwk')):
        if not os.path.lexists(f'{d}/{x}'): os.symlink(y, f'{d}/{x}')
    r = S.score(d, 'x'); r['g'] = gscore(d, 'x')['gexact']; return r
for cfg in sys.argv[1:]:
    M = {}
    for a in ARMS:
        r = {s: [sc(cfg, s, a, h) for h in SEEDS] for s in L + B}
        M[a] = {s: {m: int(sum(x[m] for x in v) >= 2) for m in ('k', 'o2o', 'exact', 'g')} for s, v in r.items()}
        print(f'{cfg:11} {a:4}', ' | '.join(f"{m} lin {sum(M[a][s][m] for s in L):2} br {sum(M[a][s][m] for s in B):2} all {sum(M[a][s][m] for s in L+B):2}" for m in ('k', 'o2o', 'exact', 'g')))
    for x, y in PAIRS:
        if x in M and y in M:
            up = [s for s in L+B if M[x][s]['exact'] > M[y][s]['exact']]; dn = [s for s in L+B if M[x][s]['exact'] < M[y][s]['exact']]
            print(f'   exact {x} vs {y}: {len(up)}:{len(dn)} p {S.p2(len(up), len(dn)):.2g} up {up} down {dn}')
