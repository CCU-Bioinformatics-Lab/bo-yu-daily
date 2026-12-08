"""Attempt 36: infer the clone tree from cross-cluster read co-occurrence (rule fixed before 5-clone runs).
For clusters X (higher CCF) and Y: f = n11 / (n11 + n10 + n01) over reads spanning one SNV of each;
X is an ancestor of Y if f > 0.2 and those reads >= 5. Parent of Y = its lowest-CCF ancestor, else the
trunk (highest-CCF cluster). Prints the parent map; used by score_pairs_tree in compare scripts."""
import csv, collections, sys
sys.path.insert(0, 'autoexp/20261208b')
import score_clusters as S

def infer(IN, CD, s, thr=0.2, min_reads=5):
    cc = S.ccfs_cn(f'{IN}/in{s}/data_hp.tsv', f'{CD}/clusters_s{s}.tsv')
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(f'{CD}/clusters_s{s}.tsv'), delimiter='\t')}
    cnt = collections.defaultdict(lambda: [0, 0, 0])
    for p in csv.DictReader(open(f'{IN}/in{s}/pairs.tsv'), delimiter='\t'):
        ci, cj = cl.get(p['mutation_i']), cl.get(p['mutation_j'])
        if ci is None or cj is None or ci == cj: continue
        k = tuple(sorted((ci, cj))); c = cnt[k]
        c[0] += int(p['n11']); c[1] += int(p['n10']); c[2] += int(p['n01'])
    order = sorted(cc, key=lambda c: -cc[c][0]); trunk = order[0]
    parent = {}
    for idx, y in enumerate(order[1:], 1):
        anc = []
        for x in order[1:idx]:
            n11, n10, n01 = cnt[tuple(sorted((x, y)))]
            tot = n11 + n10 + n01
            if tot >= min_reads and n11 / tot > thr: anc.append(x)
        parent[y] = min(anc, key=lambda x: cc[x][0]) if anc else trunk
    return trunk, parent
