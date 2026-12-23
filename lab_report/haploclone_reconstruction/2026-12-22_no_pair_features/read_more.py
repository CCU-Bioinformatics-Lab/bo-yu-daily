"""Longer reads / more depth on the tree 28 type, truth = 3 clones. Baseline = cell ccf28_n28 of ../2026-12-22_parent_child_compare (20 kb, 40x; same seeds). usage: python3 read_more.py > more.txt"""
import collections, glob, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../2026-12-22_parent_child_compare')
import lib, lib2
A = (('20 kb, 40x', lib.DATA + '/ccf28_n28'), ('100 kb, 40x', '/bip8_disk/boyu114/autoexp_runs/data/no_pair_features_20261222/read100kb'), ('20 kb, 120x', '/bip8_disk/boyu114/autoexp_runs/data/no_pair_features_20261222/depth120'))
for nm, d in A:
    v = []; miss = 0
    for W in sorted(glob.glob(d + '/s*')):
        f = lib2.fit(W)
        if f is None: miss += 1; continue
        X = lib.cross_raw(W, '2', '3'); v.append((f['K'], sum(x[2][1] for x in X), len(X), lib2.tree_ok(W)[0], any(abs(a - .573) <= .05 and abs(b - .4926) <= .05 for i, a in enumerate(f['ccf']) for j, b in enumerate(f['ccf']) if i != j) and f['K'] == 3))
    n = len(v)
    if n: print(nm, f'| runs {n} missing {miss} | 3 clusters {sum(x[0] == 3 for x in v)} | more than 3 {sum(x[0] > 3 for x in v)} | whole tree right {sum(x[3] for x in v)} | both CCFs within 0.05 {sum(x[4] for x in v)} | no spanning pair {sum(x[2] == 0 for x in v)} | mean 10 reads {sum(x[1] for x in v) / n:.2f} | 3 clusters by 10 reads', {t: f'{sum(x[0] == 3 for x in v if g(x[1]))}/{sum(g(x[1]) for x in v)}' for t, g in (('0', lambda k: k == 0), ('1', lambda k: k == 1), ('>=2', lambda k: k >= 2))})
