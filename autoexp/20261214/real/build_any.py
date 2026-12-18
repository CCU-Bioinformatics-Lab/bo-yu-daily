"""Real HG008 ONT lab set: somatic SNVs with a single-cell label other than 'none' (c4 data_hp + pairs), and the
reference-sample Rv from labelled truncal SNVs (moment formula of A7 with E). usage: python3 build.py <out W> <E>"""
import csv, sys, os, numpy as np
W, E = sys.argv[1], float(sys.argv[2]); os.makedirs(f'{W}/in', exist_ok=True); os.makedirs(f'{W}/work', exist_ok=True)
C = '/bip8_disk/boyu114/hg008_haploclone'; CP = os.environ.get('PB_INPUT')
lab = {r['mutation_id']: r['layer'] for r in csv.DictReader(open(f'{C}/input/labels.tsv'), delimiter='\t')}
rows = list(csv.DictReader(open(f'{CP}/data_hp.tsv' if CP else f'{C}/c4/data_hp.tsv'), delimiter='\t'))
keep = [r for r in rows if lab.get(r['mutation_id'], 'none') != 'none' and r['snv_hp'] in ('HP1', 'HP2')]
ids = {r['mutation_id'] for r in keep}
with open(f'{W}/in/data_hp.tsv', 'w') as f:
    w = csv.DictWriter(f, rows[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(keep)
P = list(csv.DictReader(open(os.environ.get('PB_PAIRS') or f'{C}/c4/pairs.tsv'), delimiter='\t'))
with open(f'{W}/in/pairs.tsv', 'w') as f:
    w = csv.DictWriter(f, P[0].keys(), delimiter='\t'); w.writeheader(); w.writerows([q for q in P if q['mutation_i'] in ids and q['mutation_j'] in ids])
with open(f'{W}/in/labels.tsv', 'w') as f:
    f.write('mutation_id\tlayer\n'); [f.write(f"{m}\t{lab[m]}\n") for m in sorted(ids)]
# reference Rv from labelled truncal (own HP)
a = []; n = []
for r in keep:
    if lab[r['mutation_id']] != 'truncal': continue
    h = r['snv_hp'][-1]; x = int(r[f'alt_hp{h}']); y = x + int(r[f'ref_hp{h}'])
    if y >= 8: a.append(x); n.append(y)
a = np.array(a, float); n = np.array(n, float); pb = a.sum() / n.sum()
V = (((a - n * pb) ** 2).sum() - (n * pb * (1 - pb)).sum()) / (n * (n - 1)).sum()
cb = (pb - E) / (1 - 2 * E); rv = max(0, V) / (E * (1 - 2 * cb)) ** 2
from collections import Counter
print('snvs', len(keep), Counter(lab[m] for m in ids), 'pairs kept', sum(1 for q in P if q['mutation_i'] in ids and q['mutation_j'] in ids), 'truncal n', len(a), 'pb', round(pb, 4), 'Rv_ref', round(rv, 2))
