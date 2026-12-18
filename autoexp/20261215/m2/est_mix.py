"""Reference calibration for M2b from LABELLED truncal SNVs (own HP): outlier fraction PI = share of sites with
alt->ref > 0.3 (depth >= 10), RATE = their mean error; R0 = excess-variance multiplier of the rest relative to E.
usage: python3 est_mix.py <E> <W> [<W> ...]   (W = tree dirs with in/data_hp.tsv and in/truth.tsv)"""
import sys, csv, numpy as np
E = float(sys.argv[1]); r = []; n = []
for W in sys.argv[2:]:
    tr = {x['mutation_id']: float(x['true_ccf']) for x in csv.DictReader(open(f'{W}/in/truth.tsv'), delimiter='\t')}
    for x in csv.DictReader(open(f'{W}/in/data_hp.tsv'), delimiter='\t'):
        if tr.get(x['mutation_id'], 0) < 0.999 or x['snv_hp'] not in ('HP1', 'HP2'): continue
        h = x['snv_hp'][-1]; a = int(x[f'alt_hp{h}']); b = int(x[f'ref_hp{h}'])
        if a + b >= 10: r.append(b); n.append(a + b)
r = np.array(r, float); n = np.array(n, float); e = r / n
out = e > 0.3; PI = out.mean(); RATE = e[out].mean() if out.any() else 0.4
ri, ni = r[~out], n[~out]; mu = ri.sum() / ni.sum()
V = (((ri - ni * mu) ** 2).sum() - (ni * mu * (1 - mu)).sum()) / (ni * (ni - 1)).sum()
print(f'sites {len(e)} PI {PI:.4f} RATE {RATE:.3f} inlier mean {mu:.4f} R0 {max(V, 0) / mu ** 2:.2f}')
