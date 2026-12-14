"""Score G1 grid: per cfg and arm, majority-vote (>=2/3 haploclone seeds) k / o2o / exact, split linear / branch; paired vs a reference cfg+arm.
usage: python3 score_grid.py cfg1 cfg2 ...   (first cfg = reference for paired tests)"""
import sys, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
import score as S
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
N = '/bip8_disk/boyu114/autoexp_20261212b_data/g1'
def sc(cfg, s, arm, h):
    W = f'{N}/{cfg}/s{s}'; O = f'{W}/{arm}/h{h}'
    if not os.path.exists(f'{O}/map.nwk'): return None
    for x in ('map.tsv', 'map.nwk'):
        dst = f'{W}/{arm}_h{h}_{x}'
    os.makedirs(f'{W}/sc_{arm}_h{h}', exist_ok=True)
    for a, b in (('in', f'{W}/in'), ('x_map.tsv', f'{O}/map.tsv'), ('x_map.nwk', f'{O}/map.nwk')):
        p = f'{W}/sc_{arm}_h{h}/{a}'
        if not os.path.lexists(p): os.symlink(b, p)
    return S.score(f'{W}/sc_{arm}_h{h}', 'x')
res = {}
for cfg in sys.argv[1:]:
    for arm in (sys.argv[0] and __import__('os').environ.get('ARMS', 'hp hpp orp').split()):
        r = {s: [sc(cfg, s, arm, h) for h in (1, 2, 3)] for s in L + B}
        if any(None in v for v in r.values()): print(cfg, arm, 'incomplete'); continue
        res[(cfg, arm)] = {s: {m: int(sum(x[m] for x in v) >= 2) for m in ('k', 'o2o', 'exact')} for s, v in r.items()}
        R = res[(cfg, arm)]
        print(f'{cfg:12} {arm:4}', ' | '.join(f"{m} lin {sum(R[s][m] for s in L):2} br {sum(R[s][m] for s in B):2} all {sum(R[s][m] for s in L+B):2}" for m in ('k', 'o2o', 'exact')))
ref = sys.argv[1]
print('--- paired exact (majority) vs', ref)
for (cfg, arm), R in res.items():
    if (ref, arm) not in res or cfg == ref: continue
    Z = res[(ref, arm)]; up = [s for s in L+B if R[s]['exact'] > Z[s]['exact']]; dn = [s for s in L+B if R[s]['exact'] < Z[s]['exact']]
    print(f'{cfg} {arm}: {len(up)}:{len(dn)} p {S.p2(len(up), len(dn)):.2g} up {up} down {dn}')
