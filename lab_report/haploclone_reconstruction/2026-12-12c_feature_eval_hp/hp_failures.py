"""Balanced set: why the HP arm still fails (2026-12-12). For each wrong tree: shape, type (K fewer / K more / SNVs misassigned /
tree shape wrong), smallest subclone CCF, smallest subclone SNV count, parent-child CCF gap (linear), sibling CCF sum (branching).
usage: python3 hp_failures.py > hp_failures.txt"""
import collections
from score import score, D, tsv
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
cnt = collections.Counter(); rows = []
for shape, ss in (('linear', L), ('branch', B)):
    for s in ss:
        W = f'{D}/s{s}'; r = score(W, 'hp')
        if r['exact']: continue
        tt = tsv(f'{W}/in/truth_tree.tsv'); n = collections.Counter(x['clone'] for x in tsv(f'{W}/in/truth.tsv'))
        sub = [x for x in tt if x['parent'] != 'root']; ccf = {x['clone']: float(x['true_ccf']) for x in tt}
        minccf = min(ccf[x['clone']] for x in sub); minsnv = min(n[x['clone']] for x in sub)
        typ = 'K fewer' if r['ki'] < r['kt'] else 'K more' if r['ki'] > r['kt'] else 'SNVs misassigned' if not r['o2o'] else 'tree shape wrong'
        if minccf < 0.05 or minsnv < 30: cause = 'tiny clone (CCF<0.05 or <30 SNV)'
        elif shape == 'linear':
            gap = min(ccf[x['parent']] - ccf[x['clone']] for x in sub); cause = 'close CCF parent-child (gap<0.1)' if gap < 0.1 else 'other'
        else:
            cause = 'siblings look nested (CCF sum<=1)' if sum(ccf[x['clone']] for x in sub) <= 1 else 'other'
        cnt[(shape, typ, cause)] += 1
        rows.append((s, shape, typ, cause, round(minccf, 2), minsnv))
for r in rows: print(*r, sep='\t')
print('--- counts (shape, type, cause)')
for k, v in sorted(cnt.items()): print(v, *k, sep='\t')
