"""Segstate arms vs default pre-clustering on the 50 CN trees. usage: python3 score_seg.py > summary_seg.txt"""
import sys
sys.path.insert(0, '../2026-12-12c_feature_eval_hp'); import score as s1
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
D = '/bip8_disk/boyu114/feature_eval_20261212_data/cn'
res = {s: {a: s1.score(f'{D}/s{s}', a) for a in ('hp', 'hps', 'hpp', 'hpps')} for s in L + B}
for grp, ss in (('linear', L), ('branch', B), ('all', L + B)):
    out = []
    for met in ('k', 'o2o', 'exact'):
        line = met + ' ' + ' '.join(f'{a} {sum(res[s][a][met] for s in ss)}' for a in ('hp', 'hps', 'hpp', 'hpps'))
        for x, y in (('hp', 'hps'), ('hpp', 'hpps')):
            up = sum(res[s][y][met] > res[s][x][met] for s in ss); dn = sum(res[s][y][met] < res[s][x][met] for s in ss)
            line += f' [{y} vs {x} {up}:{dn} p {s1.p2(up, dn):.2g}]'
        out.append(line)
    print(f'[{grp}, of {len(ss)}] ' + ' | '.join(out))
