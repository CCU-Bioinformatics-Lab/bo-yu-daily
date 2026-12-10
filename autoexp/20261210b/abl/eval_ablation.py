"""Ablation scoring (autoexp 20261210b PROTOCOL (A)). usage: eval_ablation.py <cfg_dir> <seed_offset>
Per tree: k_pre, k_true, k_detect, count_ok, compat_ok (autoexp/20261208b/score_clusters.py, unchanged),
trunk_split (true trunk SNVs in >= 2 pre-clusters, 2nd largest holds >= 20 trunk SNVs), over/under (k_pre vs k_detect),
rel_ok/rel_tot (cluster-pair relation accuracy of the MAP tree, autoexp/20261208b/score_relations.py),
tree_exact (count_ok and every cluster pair's relation correct). Writes TSV to stdout."""
import csv, sys, collections, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261208b'); sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools')
os.chdir('/bip8_disk/boyu114/main_work')
from score_clusters import score
from score_relations import tree_score
W, off = sys.argv[1], int(sys.argv[2])
IN, CD, RD = f'{W}/in', f'{W}/clusters', f'{W}/run'
cols = ['seed', 'cell', 'k_pre', 'k_true', 'k_detect', 'count_ok', 'compat_ok', 'trunk_split', 'over', 'under', 'rel_ok', 'rel_tot', 'tree_exact']
print('\t'.join(cols))
for s in range(off + 1, off + 81):
    i = s - off; cell = ('N3' if i <= 40 else 'N5') + ('d40' if ((i - 1) // 20) % 2 == 0 else 'd60')
    if not os.path.exists(f'{CD}/clusters_s{s}.tsv'):
        print('\t'.join([str(s), cell] + ['NA'] * (len(cols) - 2))); continue
    r = score(IN, CD, s)
    tree = {x['clone']: x['parent'] for x in csv.DictReader(open(f'{IN}/in{s}/truth_tree.tsv'), delimiter='\t')}
    trunk = [c for c, p in tree.items() if p == 'root'][0]
    tc = {x['mutation_id']: x['clone'] for x in csv.DictReader(open(f'{IN}/in{s}/truth.tsv'), delimiter='\t')}
    cl = {x['mutation_id']: x['cluster_id'] for x in csv.DictReader(open(f'{CD}/clusters_s{s}.tsv'), delimiter='\t')}
    cnt = sorted(collections.Counter(cl[m] for m in cl if tc.get(m) == trunk).values(), reverse=True)
    split = int(len(cnt) >= 2 and cnt[1] >= 20)
    t = tree_score(IN, CD, RD, s)
    ok, tot = t if t else (None, None)
    exact = int(bool(r['count_ok']) and t is not None and ok == tot)
    row = [s, cell, r['k_pre'], r['k_true'], r['k_detect'], r['count_ok'], r['compat_ok'], split,
           int(r['k_pre'] > r['k_detect']), int(r['k_pre'] < r['k_detect']), ok, tot, exact]
    print('\t'.join('NA' if v is None else str(v) for v in row))
