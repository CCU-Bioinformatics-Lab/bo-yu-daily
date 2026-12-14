"""B1 scoring: arms hpp / tr / tr0 on a B1 output dir, haploclone seeds 1 4 5 majority; paired tr vs hpp, tr vs tr0.
usage: python3 b1/score.py <out dir>"""
import sys, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
import score as S
from gscore import gscore
from score_arm import L, B
OUT = sys.argv[1]; SEEDS = (1, 4, 5)
def sc(s, a, h):
    W = f'{OUT}/s{s}'; d = f'{W}/sc_{a}_h{h}'; O = f'{W}/{a}/h{h}'; os.makedirs(d, exist_ok=True)
    for x, y in (('in', f'{W}/in'), ('x_map.tsv', f'{O}/map.tsv'), ('x_map.nwk', f'{O}/map.nwk')):
        if not os.path.lexists(f'{d}/{x}'): os.symlink(y, f'{d}/{x}')
    r = S.score(d, 'x'); r['g'] = gscore(d, 'x')['gexact']; return r
res = {a: {s: [sc(s, a, h) for h in SEEDS] for s in L + B} for a in ('hpp', 'tr', 'tr0')}
maj = {a: {s: {m: int(sum(x[m] for x in v) >= 2) for m in ('k', 'o2o', 'exact', 'g')} for s, v in r.items()} for a, r in res.items()}
for a in maj:
    print(a, ' | '.join(f"{m} lin {sum(maj[a][s][m] for s in L)} br {sum(maj[a][s][m] for s in B)} all {sum(maj[a][s][m] for s in L+B)}" for m in ('k', 'o2o', 'exact', 'g')))
for x, y in (('tr', 'hpp'), ('tr', 'tr0'), ('tr0', 'hpp')):
    for m in ('exact', 'g'):
        up = [s for s in L+B if maj[x][s][m] > maj[y][s][m]]; dn = [s for s in L+B if maj[x][s][m] < maj[y][s][m]]
        print(f'{m} {x} vs {y}: {len(up)}:{len(dn)} p {S.p2(len(up), len(dn)):.2g} up {up} down {dn}')
