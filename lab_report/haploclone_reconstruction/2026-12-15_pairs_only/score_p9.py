"""Page 9 redo (2026-12-15, user: hp / read_pair / hp+read_pair under one clustering, and what kind of tree each rebuilds).
All arms: same HP pre-clustering fixed with -c, haploclone seed 1 (run_fixed.sh). fhp = tree from HP (haplotype counts),
fpair = read pairs (weight 100), fhpp = HP + read pairs (weight 1). Per tree outcome: right / clustering wrong
(clusters merged, or SNVs misassigned) / shape wrong (siblings drawn as parent-child, parent-child drawn as siblings).
Page-7 problem categories per tree from 2026-12-12c_feature_eval_hp/hp_failures.txt. usage: python3 score_p9.py > summary_p9.txt"""
import sys, collections, csv
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score, p2, newick_parents
O = '/bip8_disk/boyu114/feature_eval_20261212_data/pairsonly_20261215/fixed'
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
A = {'fhp': 'HP', 'fpair': 'read pair', 'fhpp': 'HP+read pair'}
CAT = {}
for line in open('/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp/hp_failures.txt'):
    f = line.rstrip('\n').split('\t')
    if len(f) == 6 and f[0].isdigit(): CAT[int(f[0])] = f[3].split(' (')[0]
def branching(W, arm):
    kids = collections.Counter(newick_parents(open(f'{W}/{arm}_map.nwk').read()).values())
    return any(v >= 2 for v in kids.values())
def outcome(s, arm):
    r = score(f'{O}/s{s}', arm)
    if r['exact']: return 'right'
    if not r['o2o']: return 'clusters merged' if r['ki'] < r['kt'] else 'SNVs misassigned'
    b = branching(f'{O}/s{s}', arm)
    if s in B and not b: return 'siblings drawn as parent-child'
    if s in L and b: return 'parent-child drawn as siblings'
    return 'shape other'
R = {a: {s: outcome(s, a) for s in L + B} for a in A}
for a, n in A.items():
    for nm, S in (('linear', L), ('branch', B), ('all', L + B)):
        c = collections.Counter(R[a][s] for s in S)
        print(f'{n:13s} {nm:6s}', ' | '.join(f'{k} {c[k]}' for k in ('right', 'siblings drawn as parent-child', 'parent-child drawn as siblings',
                                                               'shape other', 'clusters merged', 'SNVs misassigned')))
print('--- page-7 problem trees right (category from hp_failures.txt)')
for cat in ('siblings look nested', 'close CCF parent-child', 'tiny clone', 'other'):
    S = [s for s, c in CAT.items() if c == cat]
    print(f'{cat:24s} n {len(S):2d}', ' | '.join(f"{n} {sum(R[a][s] == 'right' for s in S)}" for a, n in A.items()))
print('--- paired exact')
for x, y in (('fpair', 'fhp'), ('fhpp', 'fhp'), ('fhpp', 'fpair')):
    up = [s for s in L + B if R[x][s] == 'right' and R[y][s] != 'right']; dn = [s for s in L + B if R[y][s] == 'right' and R[x][s] != 'right']
    print(f'{A[x]} vs {A[y]}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g}  {up} / {dn}')
