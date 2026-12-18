"""List every rooted clone tree compatible with one bulk sample (sum rule), from a cluster file + data_hp.tsv.

Cluster CCF = pooled alt / depth on each SNV's own HP (1+1, purity 1).  A tree is feasible if for every node,
CCF(node) + 2*SE >= sum of its children's CCF; the cluster with the largest CCF is the root (trunk).
Usage: python3 -I feasible_trees.py data_hp.tsv clusters.tsv  -> prints CCFs and each feasible tree (parent list).
"""
import csv, itertools, math, sys

def ccfs(data_hp, clusters):
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(clusters), delimiter='\t')}
    a, d = {}, {}
    for r in csv.DictReader(open(data_hp), delimiter='\t'):
        if r['snv_hp'] == 'NA':
            continue
        h = r['snv_hp'][-1]
        c = cl[r['mutation_id']]
        a[c] = a.get(c, 0) + int(r['alt_hp' + h]); d[c] = d.get(c, 0) + int(r['alt_hp' + h]) + int(r['ref_hp' + h])
    return {c: (a[c] / d[c], math.sqrt(max(a[c] / d[c] * (1 - a[c] / d[c]), 1e-4) / d[c])) for c in a}

def feasible(cc):
    ids = sorted(cc, key=lambda c: -cc[c][0])
    root, rest = ids[0], ids[1:]
    out = []
    # each non-root node picks a parent among nodes with larger CCF (keeps it a tree, root = trunk)
    for parents in itertools.product(*[ids[:i + 1] for i in range(len(rest))]):
        par = dict(zip(rest, parents))
        ok = all(sum(cc[k][0] for k, p in par.items() if p == n) <= cc[n][0] + 2 * cc[n][1] for n in ids)
        if ok:
            out.append(par)
    return out

def shape(par, root):
    kids = {}
    for c, p in par.items():
        kids.setdefault(p, []).append(c)
    enc = lambda n: '(' + ''.join(sorted(enc(k) for k in kids.get(n, []))) + ')'
    return enc(root)

if __name__ == '__main__':
    cc = ccfs(sys.argv[1], sys.argv[2])
    root = max(cc, key=lambda c: cc[c][0])
    print('CCF', {c: round(v[0], 3) for c, v in cc.items()})
    for par in feasible(cc):
        print('tree', par, shape(par, root))
