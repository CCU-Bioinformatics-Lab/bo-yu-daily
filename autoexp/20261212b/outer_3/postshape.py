"""Posterior mass of the true tree shape in haploclone's trace (true clusters, arm orp, seed 1): post-burn-in samples per tree_id,
shape linear/branching from trees.tsv. Ambiguous = true-shape mass in [0.3, 0.7]. usage: python3 outer_3/postshape.py cfg..."""
import sys, csv, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
from score_arm import L, B
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
N = '/bip8_disk/boyu114/autoexp_20261212b_data/g1'
for cfg in sys.argv[1:]:
    cnt = collections.Counter()
    for shape_true, ss in (('lin', L), ('br', B)):
        for s in ss:
            R = f'{N}/{cfg}/s{s}/orp/h1/run'
            par = collections.defaultdict(dict)
            for r in tsv(f'{R}/trees.tsv'): par[r['tree_id']][r['node']] = r['parent']
            def shape(t):
                p = [v for v in par[t].values() if v != '-1']
                return 'br' if len(p) != len(set(p)) else 'lin'
            c = collections.Counter(shape(r['tree_id']) for r in tsv(f'{R}/iterations.tsv'))
            m = c[shape_true] / max(sum(c.values()), 1)
            cnt[(shape_true, 'right' if m > 0.7 else 'ambiguous' if m >= 0.3 else 'wrong')] += 1
    print(cfg, 'true clusters, posterior mass of true shape (>0.7 right / 0.3-0.7 ambiguous / <0.3 wrong):', dict(sorted(cnt.items())))
