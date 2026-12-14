"""Callable version of a haploclone input dir (PROTOCOL addendum): drop SNVs with total alt < MIN_ALT (a caller would not report them).
Filters data.tsv, data_hp.tsv, pairs.tsv, truth.tsv; truth_tree.tsv drops clones left with 0 SNVs (children re-attached to the parent).
usage: filter_callable.py in_dir out_dir [min_alt=2]"""
import csv, sys, os, shutil
src, dst = sys.argv[1], sys.argv[2]; m = int(sys.argv[3]) if len(sys.argv) > 3 else 2
os.makedirs(dst, exist_ok=True)
def rows(p): f = open(p); r = csv.DictReader(f, delimiter='\t'); return r.fieldnames, list(r)
def write(p, h, rs):
    with open(p, 'w', newline='') as f:
        w = csv.DictWriter(f, h, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rs)
h, d = rows(f'{src}/data_hp.tsv'); keep = {r['mutation_id'] for r in d if int(r['alt_counts']) >= m}
write(f'{dst}/data_hp.tsv', h, [r for r in d if r['mutation_id'] in keep])
h, d = rows(f'{src}/data.tsv'); write(f'{dst}/data.tsv', h, [r for r in d if r['mutation_id'] in keep])
h, d = rows(f'{src}/pairs.tsv'); write(f'{dst}/pairs.tsv', h, [r for r in d if r['mutation_i'] in keep and r['mutation_j'] in keep])
h, d = rows(f'{src}/truth.tsv'); d = [r for r in d if r['mutation_id'] in keep]; write(f'{dst}/truth.tsv', h, d)
alive = {r['clone'] for r in d}
h, t = rows(f'{src}/truth_tree.tsv'); par = {r['clone']: r['parent'] for r in t}
def up(c):
    while c != 'root' and c not in alive: c = par[c]
    return c
out = [dict(r, parent=up(r['parent'])) for r in t if r['clone'] in alive]
write(f'{dst}/truth_tree.tsv', h, out)
shutil.copy(f'{src}/segments.tsv', f'{dst}/segments.tsv')
print(f'kept {len(keep)} SNVs, clones {len(out)}/{len(t)}')
