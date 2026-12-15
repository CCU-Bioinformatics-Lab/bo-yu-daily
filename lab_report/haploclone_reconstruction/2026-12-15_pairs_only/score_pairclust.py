"""Pairs in the clustering (2026-12-15, run_pairclust.sh, haploclone main 4f85f67, seed 1).
Arms: fpair (old binary, HP clustering fixed, pairs weight 100; from run_fixed.sh), mpair (main, same without -c: control),
ppc (+ --precluster-pairs), pps (+ --precluster-pairs-split). Same outcome types as score_p9.py.
usage: python3 score_pairclust.py > summary_pairclust.txt"""
import sys, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score, p2, newick_parents
F = '/bip8_disk/boyu114/feature_eval_20261212_data/pairsonly_20261215/'
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
A = {'fpair': ('fixed', 'HP clustering, pair tree (page 9)'), 'mpair': ('pairclust', 'same, main binary (control)'),
     'ppc': ('pairclust', '+ pairs refine clusters'), 'pps': ('pairclust', '+ pairs refine and split'),
     'pan': ('pairclust', '+ pairs refine, anchored')}
def outcome(s, arm):
    W = f'{F}{A[arm][0]}/s{s}'; r = score(W, arm)
    if r['exact']: return 'right', r
    if not r['o2o']: return ('clusters merged' if r['ki'] < r['kt'] else 'clusters split' if r['ki'] > r['kt'] else 'SNVs misassigned'), r
    kids = collections.Counter(newick_parents(open(f'{W}/{arm}_map.nwk').read()).values()); b = any(v >= 2 for v in kids.values())
    if s in B and not b: return 'siblings drawn as parent-child', r
    if s in L and b: return 'parent-child drawn as siblings', r
    return 'shape other', r
K = ('right', 'siblings drawn as parent-child', 'parent-child drawn as siblings', 'shape other', 'clusters merged', 'clusters split', 'SNVs misassigned')
R = {a: {s: outcome(s, a) for s in L + B} for a in A}
for a, (_, n) in A.items():
    c = collections.Counter(R[a][s][0] for s in L + B)
    kr = sum(R[a][s][1]['ki'] == R[a][s][1]['kt'] for s in L + B)
    print(f'{a:5s} {n:36s} clone count right {kr:2d} |', ' | '.join(f'{k} {c[k]}' for k in K))
print('--- paired exact')
for x, y in (('mpair', 'fpair'), ('ppc', 'fpair'), ('pps', 'fpair'), ('pps', 'ppc'), ('pan', 'fpair'), ('pan', 'ppc')):
    up = [s for s in L + B if R[x][s][0] == 'right' and R[y][s][0] != 'right']; dn = [s for s in L + B if R[y][s][0] == 'right' and R[x][s][0] != 'right']
    print(f'{x} vs {y}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g}  {up} / {dn}')
print('--- trees whose clustering was wrong in fpair: outcome per arm')
for s in L + B:
    if R['fpair'][s][0] in ('clusters merged', 'clusters split', 'SNVs misassigned'):
        print(s, ' | '.join(f"{a} {R[a][s][0]} (k {R[a][s][1]['ki']}/{R[a][s][1]['kt']})" for a in A))
