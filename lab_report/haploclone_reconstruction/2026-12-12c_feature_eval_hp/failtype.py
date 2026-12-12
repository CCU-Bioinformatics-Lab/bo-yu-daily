"""Failure types per arm (2026-12-12): for trees not exactly right, classify: K fewer / K more / K right but SNVs misassigned /
clustering right but tree shape wrong. Also the true-tree shape and the CCF gap of the closest parent-child pair.
usage: python3 failtype.py > failtypes.txt"""
import collections, glob, csv, sys
sys.path.insert(0, '.')
from score import score, ARMS, D, tsv
c = {a: collections.Counter() for a in ARMS}; gap = {a: collections.defaultdict(list) for a in ARMS}
for W in sorted(glob.glob(f'{D}/s*'), key=lambda w: int(w.split('/s')[-1])):
    tt = tsv(f'{W}/in/truth_tree.tsv'); ccf = {r['clone']: float(r['true_ccf']) for r in tt}
    g = min((ccf[r['parent']] - ccf[r['clone']]) for r in tt if r['parent'] != 'root') if len(tt) > 1 else 1
    shape = 'branch' if len(tt) == 3 and sum(r['parent'] != 'root' and r['parent'] == next(x['clone'] for x in tt if x['parent'] == 'root') for r in tt) == 2 else 'linear'
    for a in ARMS:
        r = score(W, a)
        k = 'exact' if r['exact'] else ('K fewer' if r['ki'] < r['kt'] else 'K more' if r['ki'] > r['kt'] else 'SNVs misassigned' if not r['o2o'] else 'tree shape wrong')
        c[a][k] += 1; gap[a][k].append(g)
        c[a]['shape_' + shape + ('_ok' if r['exact'] else '_fail')] += 1
for a in ARMS:
    print(a, dict(c[a]))
    for k, v in gap[a].items(): print(f'   {k}: n {len(v)}, median min parent-child CCF gap {sorted(v)[len(v)//2]:.2f}')
