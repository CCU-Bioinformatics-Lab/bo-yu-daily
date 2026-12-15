"""Slide 10 under the page-9 definition (2026-12-15): HP+read pair = fhpp (HP pre-clustering fixed, HP counts + pairs, seed 1);
ohpp = same with the true clusters. Wrong trees split into clustering (right with true clusters) and tree shape (still wrong).
usage: python3 score_limit_fixed.py > limit_fixed.txt"""
import sys, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score, newick_parents
O = '/bip8_disk/boyu114/feature_eval_20261212_data/pairsonly_20261215/fixed'
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
H = {s: score(f'{O}/s{s}', 'fhpp') for s in L + B}; Q = {s: score(f'{O}/s{s}', 'ohpp') for s in L + B}
def branching(s):
    return any(v >= 2 for v in collections.Counter(newick_parents(open(f'{O}/s{s}/ohpp_map.nwk').read()).values()).values())
wrong = [s for s in L + B if not H[s]['exact']]
clu = [s for s in wrong if Q[s]['exact']]; shp = [s for s in wrong if not Q[s]['exact']]
sib = [s for s in shp if s in B and not branching(s)]
print(f'HP+read pair (fixed HP clustering) exact {50 - len(wrong)}/50; wrong {len(wrong)} = clustering {len(clu)} + shape {len(shp)}')
print(f'true clusters exact {sum(Q[s]["exact"] for s in L + B)}/50')
print(f'shape: siblings drawn as parent-child {len(sib)} {sib}; other {len(shp) - len(sib)} {[s for s in shp if s not in sib]}')
print(f'clustering {clu}')
