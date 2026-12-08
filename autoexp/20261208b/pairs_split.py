"""Attempt 35: use read co-occurrence to split pre-clusters that hold more than one clone.
Two SNVs of one clone appear together on every read that spans both (patterns 11 or 00 only).
A read with only one of them (10 or 01) means the two SNVs belong to different clones.
Rules fixed before results: a pair is 'different' if n10 + n01 >= MIN_DISC (default 1; noise-free
simulation) and 'same' if n11 >= 2 and n10 + n01 == 0. Within a cluster, SNVs linked by 'same'
edges form groups (union-find); groups joined by a 'different' edge are split into their own
cluster (greedy 2-colouring of the group graph); SNVs without pairs stay in the largest part.
Usage: python3 pairs_split.py data_hp.tsv pairs.tsv clusters_in.tsv clusters_out.tsv [MIN_DISC]"""
import csv, sys, collections
data_hp, pairs_f, cin, cout = sys.argv[1:5]
MIN_DISC = int(sys.argv[5]) if len(sys.argv) > 5 else 1
rows = list(csv.DictReader(open(cin), delimiter='\t'))
cl = {r['mutation_id']: r['cluster_id'] for r in rows}
parent = {}
def find(x):
    parent.setdefault(x, x)
    while parent[x] != x:
        parent[x] = parent[parent[x]]; x = parent[x]
    return x
diff = []
for p in csv.DictReader(open(pairs_f), delimiter='\t'):
    i, j = p['mutation_i'], p['mutation_j']
    if i not in cl or j not in cl or cl[i] != cl[j]: continue
    n11, n10, n01 = int(p['n11']), int(p['n10']), int(p['n01'])
    if n10 + n01 >= MIN_DISC: diff.append((i, j))
    elif n11 >= 2: parent[find(i)] = find(j)
# group graph per cluster
adj = collections.defaultdict(set)
for i, j in diff:
    gi, gj = find(i), find(j)
    if gi != gj: adj[gi].add(gj); adj[gj].add(gi)
colour = {}
for g in adj:
    if g in colour: continue
    colour[g] = 0; stack = [g]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in colour: colour[y] = 1 - colour[x]; stack.append(y)
next_id = max(int(c) for c in cl.values()) + 1
new_of = {}
split_clusters = set()
for m in cl:
    g = find(m) if m in parent else None
    if g is not None and g in colour and colour[g] == 1:
        key = cl[m]
        if key not in new_of: new_of[key] = str(next_id); next_id += 1
        split_clusters.add(key)
with open(cout, 'w') as fh:
    fh.write('mutation_id\tsample_id\tcluster_id\n')
    for r in rows:
        m = r['mutation_id']; c = r['cluster_id']
        g = find(m) if m in parent else None
        if g is not None and g in colour and colour[g] == 1: c = new_of[r['cluster_id']]
        fh.write(f"{m}\t{r['sample_id']}\t{c}\n")
print(f'different pairs within clusters: {len(diff)}; clusters split: {len(split_clusters)}', file=sys.stderr)
