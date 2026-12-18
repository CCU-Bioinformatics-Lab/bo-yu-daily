"""Dense setting (100 kb, 25 SNV/Mb; run_dense.sh): pairs in the clustering, same outcome types as score_pairclust.py,
plus pair coverage. usage: python3 score_dense.py [dense|r25k] > summary_<dir>.txt"""
import sys, collections, csv, statistics as st
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score, p2, newick_parents
O = '/bip8_disk/boyu114/feature_eval_20261212_data/pairsonly_20261215/' + (sys.argv[1] if len(sys.argv) > 1 else 'dense')
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
A = {'mpair': 'HP clustering only', 'ppc': '+ pairs refine', 'pps': '+ pairs refine and split', 'pan': '+ pairs refine, anchored'}
def outcome(s, arm):
    W = f'{O}/s{s}'; r = score(W, arm)
    if r['exact']: return 'right', r
    if not r['o2o']: return ('clusters merged' if r['ki'] < r['kt'] else 'clusters split' if r['ki'] > r['kt'] else 'SNVs misassigned'), r
    kids = collections.Counter(newick_parents(open(f'{W}/{arm}_map.nwk').read()).values()); b = any(v >= 2 for v in kids.values())
    if s in B and not b: return 'siblings drawn as parent-child', r
    if s in L and b: return 'parent-child drawn as siblings', r
    return 'shape other', r
fr = []
for s in L + B:
    n = sum(1 for _ in open(f'{O}/s{s}/in/truth.tsv')) - 1; has = set()
    for r in csv.DictReader(open(f'{O}/s{s}/in/pairs.tsv'), delimiter='\t'):
        if sum(int(r[x]) for x in ('n11', 'n10', 'n01', 'n00')): has |= {r['mutation_i'], r['mutation_j']}
    fr.append(100 * len(has) / n)
print(f'SNVs with >=1 pair: mean {st.mean(fr):.1f}% (range {min(fr):.1f}-{max(fr):.1f})')
K = ('right', 'siblings drawn as parent-child', 'parent-child drawn as siblings', 'shape other', 'clusters merged', 'clusters split', 'SNVs misassigned')
R = {a: {s: outcome(s, a) for s in L + B} for a in A}
for a, n in A.items():
    c = collections.Counter(R[a][s][0] for s in L + B); kr = sum(R[a][s][1]['ki'] == R[a][s][1]['kt'] for s in L + B)
    print(f'{a:5s} {n:26s} clone count right {kr:2d} |', ' | '.join(f'{k} {c[k]}' for k in K))
print('--- paired exact')
for x, y in (('ppc', 'mpair'), ('pps', 'mpair'), ('pan', 'mpair'), ('pps', 'ppc')):
    up = [s for s in L + B if R[x][s][0] == 'right' and R[y][s][0] != 'right']; dn = [s for s in L + B if R[y][s][0] == 'right' and R[x][s][0] != 'right']
    print(f'{x} vs {y}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g}  {up} / {dn}')
print('--- trees whose clustering was wrong with HP only: outcome per arm')
for s in L + B:
    if R['mpair'][s][0] in ('clusters merged', 'clusters split', 'SNVs misassigned'):
        print(s, ' | '.join(f"{a} {R[a][s][0]} (k {R[a][s][1]['ki']}/{R[a][s][1]['kt']})" for a in A))
