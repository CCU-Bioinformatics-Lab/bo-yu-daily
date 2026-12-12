#!/usr/bin/env python3
"""U1 (autoexp 20261212): for under-split trees of feature F, find true clone pairs whose majority cluster is the same
and compute z = |v1-v2| / sqrt(v1(1-v1)/(d n1) + v2(1-v2)/(d n2)), v = purity*CCF (HP, one copy), d = mean HP depth.
usage: ubound.py F off1,off2..."""
import csv, glob, sys, collections, numpy as np
G = '/bip8_disk/boyu114/autoexp_20261212_data/grid'; F = sys.argv[1]; offs = sys.argv[2].split(',')
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t')); Z = []
for o in offs:
    for c in ['e_c100_p0.7', 'e_c100_p0.9', 'e_c40_p0.7', 'e_c40_p0.9']:
        W = f'{G}/{c}_o{o}'
        for f in glob.glob(f'{W}/{F}/clusters/clusters_s*.tsv'):
            s = f.split('_s')[-1][:-4]; I = f'{W}/in/in{s}'; cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
            rows = tsv(f'{I}/data_hp.tsv'); tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
            ccf = {r['clone']: float(r['true_ccf']) for r in tsv(f'{I}/truth_tree.tsv')}
            pur = float(rows[0]['tumour_content']); d = np.mean([int(r['alt_hp' + r['snv_hp'][-1]]) + int(r['ref_hp' + r['snv_hp'][-1]]) for r in rows])
            bt = collections.defaultdict(collections.Counter)
            for m, k in cl.items():
                if m in tc: bt[tc[m]][k] += 1
            if len(set(cl.values())) >= len(bt): continue
            maj = {t: x.most_common(1)[0][0] for t, x in bt.items()}; nn = {t: sum(x.values()) for t, x in bt.items()}
            ts = list(bt)
            for i in range(len(ts)):
                for j in range(i + 1, len(ts)):
                    a, b = ts[i], ts[j]
                    if maj[a] != maj[b]: continue
                    v1, v2 = pur * ccf[a], pur * ccf[b]
                    se = np.sqrt(v1 * (1 - v1) / (d * nn[a]) + v2 * (1 - v2) / (d * nn[b]))
                    Z.append((abs(v1 - v2) / se, abs(ccf[a] - ccf[b]), c, o, s))
Z.sort(); z = np.array([x[0] for x in Z])
print(f'{F} offs {sys.argv[2]}: merged pairs {len(z)}; z<3 {np.mean(z < 3):.2f}; z<5 {np.mean(z < 5):.2f}; z>=10 {np.mean(z >= 10):.2f}; median dCCF {np.median([x[1] for x in Z]):.3f}')
for x in Z[-5:]: print('  largest z', [round(x[0], 1), round(x[1], 3), x[2], x[3], x[4]])
