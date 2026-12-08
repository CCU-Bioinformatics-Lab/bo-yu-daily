"""Score MAP tree shapes of haploclone runs (attempt 37): among trees whose pre-cluster count is right,
is the MAP rooted shape equal to the truth? Usage: python3 score_map_shape.py IN_DIR CLUSTER_DIR RUN_DIR FROM TO"""
import csv, sys, os
sys.path.insert(0, 'autoexp/20261208b'); sys.path.insert(0, 'autoexp/20261208'); sys.path.insert(0, 'tools')
import score_clusters as S, feasible_trees as F
from eval_diplosim_haploclone import newick_parents
IN, CD, RD, a, b = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
n = ok = 0
for s in range(a, b + 1):
    r = S.score(IN, CD, s)
    nwk = f'{RD}/r_s{s}_map.nwk'
    if not r['count_ok'] or not os.path.exists(nwk): continue
    t = list(csv.DictReader(open(f'{IN}/in{s}/truth_tree.tsv'), delimiter='\t'))
    troot = [x['clone'] for x in t if x['parent'] == 'root'][0]
    tshape = F.shape({x['clone']: x['parent'] for x in t if x['parent'] != 'root'}, troot)
    ip = {c: p for c, p in newick_parents(open(nwk).read()).items() if c != 'root'}
    roots = [c for c, p in ip.items() if p == 'root']
    if len(roots) != 1: n += 1; continue
    ishape = F.shape({c: p for c, p in ip.items() if p != 'root'}, roots[0])
    n += 1; ok += ishape == tshape
print(f'count-right trees with MAP {n}: MAP shape right {ok}')
