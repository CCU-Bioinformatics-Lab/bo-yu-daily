"""Drop true SNVs (truth clone != "0") at random with probability RATE (seeded), in data_hp.tsv and pairs.tsv of IN (in place copy to OUT).
usage: python3 drop_tp.py IN OUT RATE SEED"""
import csv, sys, os, shutil, random
I, O, rate, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
os.makedirs(O, exist_ok=True); rnd = random.Random(seed)
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
rows = tsv(f'{I}/data_hp.tsv'); keep = [r for r in rows if tc[r['mutation_id']] == '0' or rnd.random() >= rate]; kid = {r['mutation_id'] for r in keep}
with open(f'{O}/data_hp.tsv', 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(keep)
pr = tsv(f'{I}/pairs.tsv')
with open(f'{O}/pairs.tsv', 'w', newline='') as f:
    w = csv.DictWriter(f, ['mutation_i', 'mutation_j', 'hap', 'n11', 'n10', 'n01', 'n00'], delimiter='\t'); w.writeheader()
    w.writerows([p for p in pr if p['mutation_i'] in kid and p['mutation_j'] in kid])
for fn in ('segments.tsv', 'truth.tsv', 'truth_tree.tsv'): shutil.copy(f'{I}/{fn}', f'{O}/{fn}')
open(f'{O}/drop.log', 'w').write(f'dropped true {len(rows) - len(keep)} of {sum(1 for t in tc.values() if t != "0")} at rate {rate}\n')
