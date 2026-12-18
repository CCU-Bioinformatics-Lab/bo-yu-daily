"""PyClone-VI vs haploclone HP pre-clustering, clustering only (run_pyclone.sh; same metrics as cluster_only.py).
usage: python3 score_pyclone.py > summary_pyclone.txt"""
import csv, collections, sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import p2
F = '/bip8_disk/boyu114/feature_eval_20261212_data/'
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
A = {'haploclone HP': 'pairclust/s{s}/run_mpair.precluster.tsv',
     'PyClone-VI total, beta-binomial': 'pyclone/s{s}/pvt_bb.tsv', 'PyClone-VI total, binomial': 'pyclone/s{s}/pvt_b.tsv',
     'PyClone-VI own-HP, beta-binomial': 'pyclone/s{s}/pvh_bb.tsv', 'PyClone-VI own-HP, binomial': 'pyclone/s{s}/pvh_b.tsv'}
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def sc(s, f):
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{F}pairs/s{s}/in/truth.tsv')}
    ic = {r['mutation_id']: r['cluster_id'] for r in tsv(f'{F}pairsonly_20261215/' + f.format(s=s))}
    bi = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
    for m, c in ic.items(): bi[c][tc[m]] += 1; bt[tc[m]][c] += 1
    ki, kt = len(bi), len(bt); im = {c: x.most_common(1)[0][0] for c, x in bi.items()}; tm = {t: x.most_common(1)[0][0] for t, x in bt.items()}
    o2o = ki == kt and len(set(im.values())) == ki and len(set(tm.values())) == kt
    acc = sum(bt[t][c] for t, c in tm.items() if im.get(c) == t) / len(tc)
    return dict(k=ki == kt, o2o=o2o, merged=ki < kt, split=ki > kt, acc=acc, ki=ki)
R = {a: {s: sc(s, f) for s in L + B} for a, f in A.items()}
for a in A:
    v = list(R[a].values())
    print(f'{a:33s} clone count right {sum(x["k"] for x in v):2d}/50 | one-to-one {sum(x["o2o"] for x in v):2d}/50 | merged {sum(x["merged"] for x in v):2d} | '
          f'split {sum(x["split"] for x in v):2d} | SNVs in their clone\'s cluster {100 * sum(x["acc"] for x in v) / 50:.1f}% | K counts {dict(sorted(collections.Counter(x["ki"] for x in v).items()))}')
print('--- paired one-to-one vs haploclone HP')
for a in list(A)[1:]:
    up = [s for s in L + B if R[a][s]['o2o'] and not R['haploclone HP'][s]['o2o']]; dn = [s for s in L + B if R['haploclone HP'][s]['o2o'] and not R[a][s]['o2o']]
    print(f'{a}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g} {up} / {dn}')
