"""Score attempt 36: among trees whose cluster count is right, is the co-occurrence tree shape = truth?
Baselines: compatible set (sum rule) has exactly one shape and it is the truth; 'always linear'.
Usage: python3 score_pairs_tree.py IN_DIR CLUSTER_DIR FROM TO"""
import csv, sys
sys.path.insert(0, 'autoexp/20261208b'); sys.path.insert(0, 'autoexp/20261208')
import score_clusters as S, feasible_trees as F, pairs_tree as P
IN, CD, a, b = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
n = pair_ok = set_unique = set_has = lin = 0
for s in range(a, b + 1):
    r = S.score(IN, CD, s)
    if not r['count_ok']: continue
    n += 1
    t = list(csv.DictReader(open(f'{IN}/in{s}/truth_tree.tsv'), delimiter='\t'))
    troot = [x['clone'] for x in t if x['parent'] == 'root'][0]
    tshape = F.shape({x['clone']: x['parent'] for x in t if x['parent'] != 'root'}, troot)
    trunk, par = P.infer(IN, CD, s)
    pair_ok += F.shape(par, trunk) == tshape
    cc = S.ccfs_cn(f'{IN}/in{s}/data_hp.tsv', f'{CD}/clusters_s{s}.tsv'); root = max(cc, key=lambda c: cc[c][0])
    shapes = {F.shape(p, root) for p in F.feasible(cc)}
    set_has += tshape in shapes; set_unique += (len(shapes) == 1 and tshape in shapes)
    ids = sorted(cc, key=lambda c: -cc[c][0]); chain = {ids[i]: ids[i - 1] for i in range(1, len(ids))}
    lin += F.shape(chain, ids[0]) == tshape
print(f'count-right trees {n}: co-occurrence shape right {pair_ok}; compatible set unique&right {set_unique}; truth in set {set_has}; always-linear right {lin}')
