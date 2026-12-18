"""P(two clones merged) vs CCF gap (run.sh). Merged = the HP pre-clustering puts the majority of B's SNVs into A's cluster
(or finds < 3 clusters). Also the per-SNV noise d = gap / SD of own-HP VAF. usage: python3 score.py > summary.txt"""
import csv, collections, glob, math
O = '/bip8_disk/boyu114/feature_eval_20261212_data/ccfgap_20261215'
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
print('N_B  gap   d     merged/20  K<3/20  one-to-one/20')
for n in (250, 25):
    for g in ('0.02', '0.04', '0.06', '0.08', '0.10', '0.12', '0.15', '0.20', '0.25', '0.30'):
        mg = k2 = o2o = 0
        for s in range(1, 21):
            W = f'{O}/n{n}/g{g}/s{s}'
            tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
            ic = {r['mutation_id']: r['cluster_id'] for r in tsv(f'{W}/run.precluster.tsv')}
            names = {r['clone']: float(r['true_ccf']) for r in tsv(f'{W}/in/truth_tree.tsv')}
            a, b = sorted([c for c in names if names[c] < 1], key=lambda c: -names[c])
            bi = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
            for m, c in ic.items(): bi[c][tc[m]] += 1; bt[tc[m]][c] += 1
            ki = len(bi); tm = {t: x.most_common(1)[0][0] for t, x in bt.items()}; im = {c: x.most_common(1)[0][0] for c, x in bi.items()}
            k2 += ki < 3; mg += tm[a] == tm[b]
            o2o += ki == 3 and len(set(im.values())) == 3 and len(set(tm.values())) == 3
        ccf = 0.6 - float(g) / 2; sd = math.sqrt(ccf * (1 - ccf) / 20)
        print(f'{n:<4d} {g}  {float(g) / sd:4.2f}  {mg:2d}         {k2:2d}      {o2o:2d}')
