"""Real HG008 ONT lab set (autoexp/20261214/real/build.py output) with truncal SNVs subsampled to N (seed S), all non-truncal
kept; pairs restricted to kept SNVs. Purpose: make A7 finish (full set > 9.5 h in autoexp 20261214). usage: python3 subsample.py <W_full> <W_out> <N> <S>"""
import csv, sys, os, random
A, B, N, S = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
os.makedirs(f'{B}/in', exist_ok=True); os.makedirs(f'{B}/work', exist_ok=True)
lab = {r['mutation_id']: r['layer'] for r in csv.DictReader(open(f'{A}/in/labels.tsv'), delimiter='\t')}
rows = list(csv.DictReader(open(f'{A}/in/data_hp.tsv'), delimiter='\t'))
tr = [r['mutation_id'] for r in rows if lab[r['mutation_id']] == 'truncal']
random.Random(S).shuffle(tr); keepset = set(tr[:N]) | {m for m in lab if lab[m] != 'truncal'}
keep = [r for r in rows if r['mutation_id'] in keepset]
for name, rr in (('data_hp.tsv', keep),):
    with open(f'{B}/in/{name}', 'w') as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(rr)
P = list(csv.DictReader(open(f'{A}/in/pairs.tsv'), delimiter='\t'))
P2 = [q for q in P if q['mutation_i'] in keepset and q['mutation_j'] in keepset]
with open(f'{B}/in/pairs.tsv', 'w') as f:
    w = csv.DictWriter(f, P[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(P2)
with open(f'{B}/in/labels.tsv', 'w') as f:
    f.write('mutation_id\tlayer\n'); [f.write(f"{m}\t{lab[m]}\n") for m in sorted(keepset)]
from collections import Counter
print('kept', len(keep), Counter(lab[m] for m in keepset), 'pairs', len(P2))
