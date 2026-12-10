"""Redraw each phased SNV's own-haplotype alt count as BetaBinomial(own-HP depth, p, rho), p = true CCF
(1+1, purity 1; capped at 0.999 so truncal SNVs also get noise). rho = 0 keeps the binomial draw.
Usage: python3 add_noise.py IN_DIR OUT_DIR RHO SEED  (IN_DIR has data_hp.tsv, truth.tsv, truth_tree.tsv)"""
import csv, sys, shutil, numpy as np
src, dst, rho, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
import os; os.makedirs(dst, exist_ok=True)
for f in ('truth.tsv', 'truth_tree.tsv'): shutil.copy(f'{src}/{f}', f'{dst}/{f}')
ccf = {r['mutation_id']: float(r['true_ccf']) for r in csv.DictReader(open(f'{src}/truth.tsv'), delimiter='\t')}
rng = np.random.default_rng(seed)
rows = list(csv.DictReader(open(f'{src}/data_hp.tsv'), delimiter='\t')); cols = list(rows[0].keys())
for r in rows:
    h = None
    if int(r['alt_hp1']) > 0: h = '1'
    elif int(r['alt_hp2']) > 0: h = '2'
    else:
        h = {'HP1': '1', 'HP2': '2'}.get(r['snv_hp'])
    if h is None: continue
    d = int(r[f'ref_hp{h}']) + int(r[f'alt_hp{h}'])
    p = min(max(ccf[r['mutation_id']], 1e-4), 0.999)
    q = rng.beta(p * (1 - rho) / rho, (1 - p) * (1 - rho) / rho) if rho > 0 else p
    a = int(rng.binomial(d, q))
    r[f'alt_hp{h}'], r[f'ref_hp{h}'] = a, d - a
    r['snv_hp'] = f'HP{h}' if a > 0 else 'NA'
    o = '2' if h == '1' else '1'
    r['alt_counts'] = a; r['ref_counts'] = d - a + int(r[f'ref_hp{o}'])
w = csv.DictWriter(open(f'{dst}/data_hp.tsv', 'w'), cols, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
