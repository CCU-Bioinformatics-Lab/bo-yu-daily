"""Clustering alone, HP only vs read pairs in the clustering (2026-12-15, new slide after page 9; page-8 params: 20 kb, 5 SNV/Mb, same 50 trees).
Scores the pre-cluster files themselves (before any tree): clone count right, one-to-one (each true clone's majority cluster distinct and
vice versa), clusters merged / split, SNVs in their clone's cluster. Arms: HP = run_mpair.precluster.tsv; pair refine = run_ppc.precluster_pairs.tsv;
refine+split = run_pps.precluster_pairs_split.tsv; anchored = run_pan.precluster_pairs.tsv. Page-7 'clustering wrong' 17 trees from
summary_p9 outcome of fhp. usage: python3 cluster_only.py > cluster_only.txt"""
import csv, collections, sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp')
from score import p2
F = '/bip8_disk/boyu114/feature_eval_20261212_data/'
L = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31, 33, 37, 38, 39]
B = [5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77]
A = {'HP only': 'run_mpair.precluster.tsv', 'pair refine': 'run_ppc.precluster_pairs.tsv',
     'refine+split': 'run_pps.precluster_pairs_split.tsv', 'anchored': 'run_pan.precluster_pairs.tsv'}
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def sc(s, f):
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{F}pairs/s{s}/in/truth.tsv')}
    ic = {r['mutation_id']: r['cluster_id'] for r in tsv(f'{F}pairsonly_20261215/pairclust/s{s}/{f}')}
    bi = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
    for m, c in ic.items(): bi[c][tc[m]] += 1; bt[tc[m]][c] += 1
    ki, kt = len(bi), len(bt); im = {c: x.most_common(1)[0][0] for c, x in bi.items()}; tm = {t: x.most_common(1)[0][0] for t, x in bt.items()}
    o2o = ki == kt and len(set(im.values())) == ki and len(set(tm.values())) == kt
    ok = sum(x[im[c]] for c, x in bi.items()) if o2o else sum(max(x.values()) for x in bt.values()) - 0
    acc = sum(bt[t][c] for t, c in tm.items() if im.get(c) == t) / len(tc)
    return dict(k=ki == kt, o2o=o2o, merged=ki < kt, split=ki > kt, acc=acc)
R = {a: {s: sc(s, f) for s in L + B} for a, f in A.items()}
for a in A:
    v = R[a].values(); n = len(R[a])
    print(f'{a:13s} clone count right {sum(x["k"] for x in v):2d}/50 | clustering one-to-one {sum(x["o2o"] for x in v):2d}/50 | merged {sum(x["merged"] for x in v):2d} | split {sum(x["split"] for x in v):2d} | '
          f'SNVs in their clone\'s cluster {100 * sum(x["acc"] for x in v) / n:.1f}%')
print('--- paired one-to-one vs HP only')
for a in list(A)[1:]:
    up = [s for s in L + B if R[a][s]['o2o'] and not R['HP only'][s]['o2o']]; dn = [s for s in L + B if R['HP only'][s]['o2o'] and not R[a][s]['o2o']]
    print(f'{a}: {len(up)}:{len(dn)} p {p2(len(up), len(dn)):.2g} {up} / {dn}')
