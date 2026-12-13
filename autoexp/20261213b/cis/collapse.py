"""Reconstruction-side fix: collapse each <=1 kb same-HP multi-SNV event to one unit before haploclone.
Events from observed data only: SNVs sorted by (CHR, POS), consecutive ones <= SPAN bp apart with the same observed
HP (snv_hp, not NA) chain into one event. The unit keeps the first SNV's counts once (no summing); pairs touching the
other members are dropped. usage: python3 collapse.py <diplosim_out> <in_dir> <out_in_dir> [SPAN=1000]
Writes data_hp.tsv, pairs.tsv, segments.tsv (reduced), members.tsv (rep, member), truth*.tsv (full, for scoring)."""
import csv, sys, shutil
from pathlib import Path
sim, src, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]); span = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
out.mkdir(parents=True, exist_ok=True)
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
loc = {f"m{r['VAR_POS']}": (int(r['CHR']), int(r['POS'])) for r in tsv(sim / 'diplosim.tsv')}
rows = tsv(src / 'data_hp.tsv'); hdr = list(rows[0].keys())
hp = {r['mutation_id']: r['snv_hp'] for r in rows}
order = sorted(hp, key=lambda m: loc[m])
rep = {}
prev = None
for m in order:
    if prev and loc[m][0] == loc[prev][0] and loc[m][1] - loc[prev][1] <= span and hp[m] == hp[prev] != 'NA':
        rep[m] = rep[prev]
    else:
        rep[m] = m
    prev = m
keep = {m for m in rep if rep[m] == m}
with open(out / 'data_hp.tsv', 'w') as f:
    w = csv.DictWriter(f, hdr, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(r for r in rows if r['mutation_id'] in keep)
P = tsv(src / 'pairs.tsv')
with open(out / 'pairs.tsv', 'w') as f:
    w = csv.DictWriter(f, list(P[0].keys()), delimiter='\t', lineterminator='\n'); w.writeheader()
    w.writerows(q for q in P if q['mutation_i'] in keep and q['mutation_j'] in keep)
with open(out / 'members.tsv', 'w') as f:
    f.write('rep\tmember\n'); f.writelines(f'{rep[m]}\t{m}\n' for m in order if rep[m] != m)
for n in ('segments.tsv', 'truth.tsv', 'truth_tree.tsv'): shutil.copy(src / n, out / n)
tc = {r['mutation_id']: r['clone'] for r in tsv(src / 'truth.tsv')}
groups = {}
for m, r in rep.items(): groups.setdefault(r, []).append(m)
multi = [g for g in groups.values() if len(g) > 1]
pure = sum(len({tc[m] for m in g}) == 1 for g in multi)
print(f'{src.parent.name}\tsnv {len(rep)}\tunits {len(keep)}\tmulti_events {len(multi)}\tmembers_removed {len(rep) - len(keep)}\tpure_events {pure}')
