"""Attempt 39: mutation-level A1 vs A1+C4 on co-occurrence sims. Clone count (MAP nodes) vs truth,
paired per tree, plus relation accuracy of node pairs mapped to true clones by SNV majority.
Usage: python3 score_a1c4.py SET FROM TO"""
import csv, sys, os, collections
sys.path.insert(0, 'tools'); sys.path.insert(0, 'autoexp/20261208b')
from eval_diplosim_haploclone import newick_parents
from score_relations import anc_map, relation
name, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
IN = f'/bip8_disk/boyu114/autoexp_20261208b_data/pairs/{name}'
res = collections.defaultdict(dict)
for m in ('a1', 'a1c4'):
    for s in range(a, b + 1):
        d = f'autoexp/20261208b/run_{m}_{name}/r_s{s}'
        if not os.path.exists(d + '_map.nwk'): continue
        ip = {c: p for c, p in newick_parents(open(d + '_map.nwk').read()).items() if c != 'root'}
        tpar = {r['clone']: r['parent'] for r in csv.DictReader(open(f'{IN}/in{s}/truth_tree.tsv'), delimiter='\t')}
        tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{IN}/in{s}/truth.tsv'), delimiter='\t')}
        node = {r['mutation_id']: r['clone_id'] for r in csv.DictReader(open(d + '_map.tsv'), delimiter='\t')}
        maj = {}
        for n_ in set(node.values()):
            cnt = collections.Counter(tc[x] for x in node if node[x] == n_); maj[n_] = cnt.most_common(1)[0][0]
        tanc, ianc = anc_map(tpar), anc_map(ip)
        ok = tot = 0; ns = sorted(maj)
        for i in range(len(ns)):
            for j in range(i + 1, len(ns)):
                if maj[ns[i]] == maj[ns[j]]: continue
                tot += 1; ok += relation(ns[i], ns[j], ianc) == relation(maj[ns[i]], maj[ns[j]], tanc)
        distinct = len(set(maj.values()))
        res[m][s] = (len(ip), len(tpar), distinct, ok, tot)
both = sorted(set(res['a1']) & set(res['a1c4']))
for m in ('a1', 'a1c4'):
    v = [res[m][s] for s in both]
    print(f"{m}: trees {len(v)} clone count right {sum(x[0]==x[1] for x in v)}; mean nodes {sum(x[0] for x in v)/len(v):.2f}; "
          f"true clones recovered (distinct majority) {sum(x[2] for x in v)}/{sum(x[1] for x in v)}; relations {sum(x[3] for x in v)}/{sum(x[4] for x in v)}")
up = sum(res['a1c4'][s][2] > res['a1'][s][2] for s in both); dn = sum(res['a1c4'][s][2] < res['a1'][s][2] for s in both)
print(f'paired: A1+C4 recovers more true clones in {up} trees, fewer in {dn}')
