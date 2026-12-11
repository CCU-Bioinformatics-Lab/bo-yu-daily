#!/usr/bin/env python3
"""T5 (autoexp 20261211b): convert2.py, then replace the integer CN (ceil of the bulk mean) by the MAJORITY tumour state:
the (A, B) genotype carried by the largest share of tumour cells (truth/genotypes.tsv weighted by clone proportion) --
what a clonal-state CN caller reports. Changes major_cn/minor_cn (data.tsv, data_hp.tsv) and cn_hp1/cn_hp2 (A = HP1).
usage: convert3.py DIPLOSIM_OUT OUT_DIR"""
import csv, subprocess, sys, os, collections
src, out = sys.argv[1], sys.argv[2]
subprocess.run([sys.executable, '/bip8_disk/boyu114/main_work/autoexp/20261211/convert2.py', src, out], check=True, stdout=subprocess.DEVNULL)
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
props = {r['Clone']: float(r['Proportion']) for r in tsv(f'{src}/diplosim_cloneprops.tsv') if r['Is_Normal'] != 'Yes'}
g = collections.defaultdict(collections.Counter)
for r in tsv(f'{src}/truth/genotypes.tsv'):
    if r['CLONE'] in props: g[r['VAR_POS']][(int(r['A']), int(r['B']))] += props[r['CLONE']]
maj = {pos: c.most_common(1)[0][0] for pos, c in g.items()}
for f in ('data.tsv', 'data_hp.tsv'):
    rows = tsv(f'{out}/{f}')
    for r in rows:
        a, b = maj[r['mutation_id'][1:]]
        r['major_cn'], r['minor_cn'] = max(a, b), min(a, b)
        if 'cn_hp1' in r: r['cn_hp1'], r['cn_hp2'] = a, b
    with open(f'{out}/{f}', 'w', newline='') as fh:
        w = csv.DictWriter(fh, list(rows[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(rows)
