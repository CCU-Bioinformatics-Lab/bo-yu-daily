#!/usr/bin/env python3
"""R1 robustness (autoexp 20261212): perturb seg_phi per segment_id with N(0, SD) (clipped to [0.02, 0.98]; phi=0 kept),
mimicking per-segment CN-caller error. usage: phinoise.py <in_dir> <out_dir> <SD> <seed>  (copies truth files too)"""
import csv, sys, os, shutil, numpy as np
I, O, sd, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]); os.makedirs(O, exist_ok=True)
rng = np.random.default_rng(seed); rows = list(csv.DictReader(open(f'{I}/data_hp.tsv'), delimiter='\t')); dv = {}
for r in rows:
    p = float(r['seg_phi'])
    if p > 0:
        if r['segment_id'] not in dv: dv[r['segment_id']] = rng.normal(0, sd)
        r['seg_phi'] = f"{min(0.98, max(0.02, p + dv[r['segment_id']])):.4f}"
w = csv.DictWriter(open(f'{O}/data_hp.tsv', 'w'), fieldnames=list(rows[0].keys()), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
for f in ['truth.tsv', 'truth_tree.tsv']: shutil.copy(f'{I}/{f}', f'{O}/{f}')
