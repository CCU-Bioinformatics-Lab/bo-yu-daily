"""Slide 10 at haploclone seed 1 (2026-12-15): HP+pairs (feature check 2, seed 1) vs the same with true clusters (oracle_h1).
Wrong trees split into clustering (right once given true clusters) and tree shape (still wrong); shape failures split into
siblings drawn as parent-child (true branching, inferred linear) vs other. usage: python3 score_limit.py > limit_seed1.txt"""
import sys, csv
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score
F = '/bip8_disk/boyu114/feature_eval_20261212_data'; O = f'{F}/pairsonly_20261215/oracle_h1'
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import newick_parents
H = {s: score(f'{F}/pairs/s{s}', 'hpp') for s in L + B}; Q = {s: score(f'{O}/s{s}', 'orc') for s in L + B}
def linear(W, arm):
    par = newick_parents(open(f'{W}/{arm}_map.nwk').read()); kids = {}
    for c, p in par.items(): kids.setdefault(p, []).append(c)
    return all(len(v) <= 1 for k, v in kids.items() if k is not None)
wrong = [s for s in L + B if not H[s]['exact']]
clu = [s for s in wrong if Q[s]['exact']]; shp = [s for s in wrong if not Q[s]['exact']]
sib = [s for s in shp if s in B and linear(f'{O}/s{s}', 'orc')]
print(f'HP+pairs seed 1 exact {50 - len(wrong)}/50; wrong {len(wrong)} = clustering {len(clu)} (right with true clusters) + shape {len(shp)}')
print(f'oracle (true clusters) exact {sum(Q[s]["exact"] for s in L + B)}/50')
print(f'shape failures: siblings drawn as parent-child {len(sib)} {sib}; other {len(shp) - len(sib)} {[s for s in shp if s not in sib]}')
print(f'clustering {clu}')
