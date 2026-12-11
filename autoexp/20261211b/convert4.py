#!/usr/bin/env python3
"""T7 (autoexp 20261211b): convert2.py (ceil integer CN, unchanged) + per-SNV segment state columns in data_hp.tsv:
seg_a1 seg_a2 (majority tumour state, HP1/HP2 copies), seg_b1 seg_b2 (second state, = a if none), seg_phi (share of
tumour cells in b) -- what an allele-specific subclonal CN caller reports (integer state + fraction; 20261209 decision).
usage: convert4.py DIPLOSIM_OUT OUT_DIR"""
import csv, subprocess, sys, collections
src, out = sys.argv[1], sys.argv[2]
subprocess.run([sys.executable, '/bip8_disk/boyu114/main_work/autoexp/20261211/convert2.py', src, out], check=True, stdout=subprocess.DEVNULL)
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
props = {r['Clone']: float(r['Proportion']) for r in tsv(f'{src}/diplosim_cloneprops.tsv') if r['Is_Normal'] != 'Yes'}
tot = sum(props.values())
g = collections.defaultdict(collections.Counter)
for r in tsv(f'{src}/truth/genotypes.tsv'):
    if r['CLONE'] in props: g[r['VAR_POS']][(int(r['A']), int(r['B']))] += props[r['CLONE']] / tot
rows = tsv(f'{out}/data_hp.tsv')
for r in rows:
    (a, _), *rest = g[r['mutation_id'][1:]].most_common()
    b, fb = rest[0] if rest else (a, 0.0)   # >2 states: the 3rd+ are folded into a (rare: stacked subclonal events)
    r.update(seg_a1=a[0], seg_a2=a[1], seg_b1=b[0], seg_b2=b[1], seg_phi=round(fb, 4))
with open(f'{out}/data_hp.tsv', 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(rows)
