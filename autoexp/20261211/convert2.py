#!/usr/bin/env python3
"""autoexp 20261211: convert.py (frozen copy, CN_MODE=ceil) + copy-number segments for haploclone C4 / A2.
usage: convert2.py DIPLOSIM_OUT OUT_DIR
diplosim has no spatial CN segments; each position's state comes from truth/genotypes.tsv: over the tumour clones
(by proportion) state a = the most common (A, B) genotype, b = the second (else = a), phi = tumour fraction in b.
SNVs with the same (a, b, phi) share one segment_id. Overwrites segments.tsv and adds segment_id to data_hp.tsv
(only when the run has _pairs.tsv, as convert.py)."""
import csv, subprocess, sys, os, collections
src, out = sys.argv[1], sys.argv[2]
subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'convert.py'), src, out],
               check=True, env={**os.environ, 'CN_MODE': 'ceil'}, stdout=subprocess.DEVNULL)
if not os.path.exists(f'{out}/pairs.tsv'):
    sys.exit(0)
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
props = {r['Clone']: float(r['Proportion']) for r in tsv(f'{src}/diplosim_cloneprops.tsv') if r['Is_Normal'] != 'Yes'}
tot = sum(props.values())
g = collections.defaultdict(collections.Counter)
for r in tsv(f'{src}/truth/genotypes.tsv'):
    if r['CLONE'] in props:
        g[r['VAR_POS']][(int(r['A']), int(r['B']))] += props[r['CLONE']] / tot
state = {}
for pos, c in g.items():
    (a, fa), *rest = c.most_common()
    b, fb = rest[0] if rest else (a, 0.0)
    state[pos] = (a[0], a[1], b[0], b[1], round(fb, 3))
segs = {}
rows = tsv(f'{out}/data_hp.tsv')
for r in rows:
    st = state[r['mutation_id'][1:]]
    r['segment_id'] = segs.setdefault(st, f's{len(segs) + 1}')
with open(f'{out}/data_hp.tsv', 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(rows)
with open(f'{out}/segments.tsv', 'w') as f:
    f.write('segment_id\tsample_id\ta_hp1\ta_hp2\tb_hp1\tb_hp2\tphi\n')
    for st, sid in segs.items():
        f.write(f'{sid}\tS1\t{st[0]}\t{st[1]}\t{st[2]}\t{st[3]}\t{st[4]}\n')
