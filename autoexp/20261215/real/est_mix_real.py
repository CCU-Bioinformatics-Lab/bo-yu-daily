"""M2b mixture-null parameters from the REAL labelled truncal SNVs (labels.tsv layer == truncal; own-HP counts, depth >= 10),
same definitions as m2/est_mix.py. usage: python3 est_mix_real.py <W>"""
import sys, csv, numpy as np
W = sys.argv[1]
lab = {r['mutation_id']: r['layer'] for r in csv.DictReader(open(f'{W}/in/labels.tsv'), delimiter='\t')}
r = []; n = []
for x in csv.DictReader(open(f'{W}/in/data_hp.tsv'), delimiter='\t'):
    if lab.get(x['mutation_id']) != 'truncal' or x['snv_hp'] not in ('HP1', 'HP2'): continue
    h = x['snv_hp'][-1]; a = int(x[f'alt_hp{h}']); b = int(x[f'ref_hp{h}'])
    if a + b >= 10: r.append(b); n.append(a + b)
r = np.array(r, float); n = np.array(n, float); e = r / n
out = e > 0.3; PI = out.mean(); RATE = e[out].mean()
ri, ni = r[~out], n[~out]; mu = ri.sum() / ni.sum()
V = (((ri - ni * mu) ** 2).sum() - (ni * mu * (1 - mu)).sum()) / (ni * (ni - 1)).sum()
print(f'sites {len(e)} PI {PI:.4f} RATE {RATE:.3f} inlier mean {mu:.4f} R0 {max(V, 0) / mu ** 2:.2f}')
