"""M4 re-judgement with independent haploclone seeds {1,3,4,5} (seed 2 duplicates seed 1, SURPRISE 6). Per tree: mean exact over the 4
seeds for pa and hpp; paired sign test on per-tree differences; per-seed totals. Also group-level structure-exact (gscore).
usage: python3 m4/score_seeds.py > m4/score_seeds.txt"""
import sys, os
from math import comb
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
import score as S
from gscore import gscore
from score_arm import L, B
D = '/bip8_disk/boyu114/autoexp_20261212b_data'; R = '/bip8_disk/boyu114/main_work/autoexp/20261212b'
rd = lambda f: open(f'{R}/hold/{f}').read().split()
SEEDS = (1, 3, 4, 5)
def sc(base, s, arm, h, g=False):
    W = f'{base}/s{s}'; d = f'{W}/sc_{arm}_h{h}'; O = f'{W}/{arm}/h{h}'
    os.makedirs(d, exist_ok=True)
    for a, b in (('in', f'{W}/in'), ('x_map.tsv', f'{O}/map.tsv'), ('x_map.nwk', f'{O}/map.nwk')):
        if not os.path.lexists(f'{d}/{a}'): os.symlink(b, f'{d}/{a}')
    return gscore(d, 'x')['gexact'] if g else S.score(d, 'x')['exact']
def sign(up, dn):
    n = up + dn; k = min(up, dn); return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
for name, base, ss in (('tune c100d25', f'{D}/g1/c100d25', L + B), ('holdout 1', f'{D}/hold/c100d25', rd('lin.txt') + rd('br.txt')),
                       ('holdout 2', f'{D}/hold2/c100d25', rd('lin2.txt') + rd('br2.txt'))):
    for g in (False, True):
        m = {a: {s: [sc(base, s, a, h, g) for h in SEEDS] for s in ss} for a in ('hpp', 'pa')}
        per = ' '.join(f"h{h}: hpp {sum(m['hpp'][s][i] for s in ss)} pa {sum(m['pa'][s][i] for s in ss)}" for i, h in enumerate(SEEDS))
        diff = {s: sum(m['pa'][s]) - sum(m['hpp'][s]) for s in ss}
        up = sum(d > 0 for d in diff.values()); dn = sum(d < 0 for d in diff.values())
        mean = lambda a: sum(sum(v) for v in m[a].values()) / len(SEEDS)
        print(f"{name:12} {'structure' if g else 'exact    '} mean/seed hpp {mean('hpp'):.1f} pa {mean('pa'):.1f} | trees pa>hpp {up} pa<hpp {dn} sign p {sign(up, dn):.2g} | {per}")
