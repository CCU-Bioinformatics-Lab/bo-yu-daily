"""Cluster-number test variants (run_ktest.sh). Clustering only (pre-cluster file vs truth) + exact tree (pairs weight 100).
usage: python3 score_ktest.py > summary_ktest.txt"""
import sys, collections, csv
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import score, p2
O = '/bip8_disk/boyu114/feature_eval_20261212_data/pairsonly_20261215/ktest'
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
A = ['k0', 'a10', 'a20', 'b200', 'a10b200', 'bic', 'binom', 'binom_a10']
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def cl(s, a):
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{O}/s{s}/in/truth.tsv')}
    ic = {r['mutation_id']: r['cluster_id'] for r in tsv(f'{O}/s{s}/run_{a}.precluster.tsv')}
    bi = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
    for m, c in ic.items(): bi[c][tc[m]] += 1; bt[tc[m]][c] += 1
    ki, kt = len(bi), len(bt); im = {c: x.most_common(1)[0][0] for c, x in bi.items()}; tm = {t: x.most_common(1)[0][0] for t, x in bt.items()}
    return dict(k=ki == kt, o2o=ki == kt and len(set(im.values())) == ki and len(set(tm.values())) == kt, merged=ki < kt, split=ki > kt)
R = {a: {s: cl(s, a) for s in L + B} for a in A}
E = {a: {s: score(f'{O}/s{s}', a)['exact'] for s in L + B} for a in A}
for a in A:
    v = R[a].values()
    print(f'{a:10s} clone count right {sum(x["k"] for x in v):2d} | one-to-one {sum(x["o2o"] for x in v):2d} | merged {sum(x["merged"] for x in v):2d} | split {sum(x["split"] for x in v):2d} | exact tree {sum(E[a].values()):2d}')
print('--- paired vs k0 (one-to-one / exact)')
for a in A[1:]:
    for nm, M in (('o2o', {x: {s: R[x][s]['o2o'] for s in L + B} for x in A}), ('exact', E)):
        up = [s for s in L + B if M[a][s] and not M['k0'][s]]; dn = [s for s in L + B if M['k0'][s] and not M[a][s]]
        print(f'{a} {nm}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g} {up} / {dn}')
print('--- category-3 trees (25, 34, 60) and split trees')
for a in A:
    print(a, {s: ('ok' if R[a][s]['o2o'] else 'merged' if R[a][s]['merged'] else 'split' if R[a][s]['split'] else 'mis') for s in (25, 34, 60)},
          'split:', [s for s in L + B if R[a][s]['split']])
