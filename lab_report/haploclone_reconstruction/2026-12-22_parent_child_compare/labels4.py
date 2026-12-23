"""How many SNVs of tree 4 end up in the right cluster when 3 clusters are found? Clusters matched to parent / child by CCF order (parent = higher CCF). Python labels (joint_c.tsv) and Rust labels (rust_joint precluster). usage: python3 labels4.py > labels4.txt"""
import collections, glob, csv
import lib, lib2
for q in range(5):
    W = f'{lib.OLD}/q{q}/s4'; tc = {r['mutation_id']: r['clone'] for r in lib.tsv(W + '/in/truth.tsv')}
    for nm, path, ccf in (('Python', W + '/joint_c.tsv', [float(x) for x in open(W + '/joint_tree.txt').read().split('\t')[3].split(',')]), ('Rust', f'{lib.DATA}/intervene/t4_same/q{q}/tree/run_rust_joint.precluster_joint.tsv', lib2.fit(f'{lib.DATA}/intervene/t4_same/q{q}')['ccf'])):
        L = {r['mutation_id']: int(r['cluster_id']) for r in lib.tsv(path)}
        if len(ccf) < 3: print(f'draw {q} {nm}: {len(ccf)} clusters'); continue
        hi, lo = (1, 2) if ccf[1] > ccf[2] else (2, 1); n = collections.Counter((tc[m], k) for m, k in L.items()); P = sum(v for (t, _), v in n.items() if t == '5'); C = sum(v for (t, _), v in n.items() if t == '3'); a, b = n['5', hi], n['3', lo]
        print(f'draw {q} {nm}: fitted parent {ccf[hi]:.3f} (true 0.470) child {ccf[lo]:.3f} (true 0.379); parent SNVs in parent cluster {a}/{P}, child SNVs in child cluster {b}/{C}, mean of the two rates {(a / P + b / C) / 2:.2f} (0.5 = guessing)')
