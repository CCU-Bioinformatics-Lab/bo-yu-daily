#!/usr/bin/env python3
"""T6 (outer_1 candidate B): binomially thin per-HP read counts of a 100x input dir to depth d (keep prob d/100),
recompute total ref/alt, drop SNVs with alt 0 (PROTOCOL filter). usage: thin.py IN_DIR OUT_DIR d seed"""
import csv, sys, os, shutil
import numpy as np
src, out, d, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
p = d / 100.0; rng = np.random.default_rng(seed)
os.makedirs(out, exist_ok=True)
for f in ('truth.tsv', 'truth_tree.tsv'): shutil.copy(f'{src}/{f}', out)
rows = list(csv.DictReader(open(f'{src}/data_hp.tsv'), delimiter='\t'))
keep = []
for r in rows:
    for k in ('ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2', 'ref_unphased', 'alt_unphased'):
        r[k] = int(rng.binomial(int(r[k]), p))
    r['ref_counts'] = r['ref_hp1'] + r['ref_hp2'] + r['ref_unphased']
    r['alt_counts'] = r['alt_hp1'] + r['alt_hp2'] + r['alt_unphased']
    if r['alt_counts'] == 0: continue
    a1, a2 = r['alt_hp1'], r['alt_hp2']  # same rule as convert.py: observed HP = the one with more alt reads
    r['snv_hp'] = 'HP1' if a1 > a2 else 'HP2' if a2 > a1 else 'NA'
    keep.append(r)
cols = list(rows[0].keys())
with open(f'{out}/data_hp.tsv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, cols, delimiter='\t'); w.writeheader(); w.writerows(keep)
base = ['mutation_id', 'sample_id', 'ref_counts', 'alt_counts', 'major_cn', 'minor_cn', 'normal_cn', 'tumour_content']
with open(f'{out}/data.tsv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, base, delimiter='\t', extrasaction='ignore'); w.writeheader(); w.writerows(keep)
