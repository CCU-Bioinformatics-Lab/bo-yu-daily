"""Pair-split prototype vs feature check 2 (hpp) on the 50 balanced trees. usage: python3 score.py > summary.txt"""
import sys
sys.path.insert(0, '../2026-12-12c_feature_eval_hp'); import score as s1
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
D = '/bip8_disk/boyu114/feature_eval_20261212_data/pairs'
res = {s: {a: s1.score(f'{D}/s{s}', a) for a in ('hpp', 'hps')} for s in L + B}
for grp, ss in (('linear', L), ('branch', B), ('all', L + B)):
    out = []
    for met in ('k', 'o2o', 'exact'):
        a = sum(res[s]['hpp'][met] for s in ss); b = sum(res[s]['hps'][met] for s in ss)
        up = sum(res[s]['hps'][met] > res[s]['hpp'][met] for s in ss); dn = sum(res[s]['hps'][met] < res[s]['hpp'][met] for s in ss)
        out.append(f'{met} hpp {a}/{len(ss)} split {b}/{len(ss)} ({up}:{dn} p {s1.p2(up, dn):.2g})')
    print(f'[{grp}] ' + ' | '.join(out))
split = [s for s in L + B if 'split ' in open(f'{D}/s{s}/split.log').read()]
print('trees with a split:', len(split), split)
for s in split:
    print(f'  s{s}: K true {res[s]["hpp"]["kt"]}, hpp K {res[s]["hpp"]["ki"]} exact {res[s]["hpp"]["exact"]} -> split K {res[s]["hps"]["ki"]} exact {res[s]["hps"]["exact"]}')
