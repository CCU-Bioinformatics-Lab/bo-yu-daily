"""Expand a haploclone map of collapsed units back to every SNV (members take their unit's clone).
usage: python3 expand.py <members.tsv> <raw_map.tsv> <out_map.tsv>"""
import csv, sys
mem, raw, out = sys.argv[1:4]
R = list(csv.DictReader(open(raw), delimiter='\t')); by = {r['mutation_id']: r for r in R}
extra = [dict(by[r['rep']], mutation_id=r['member']) for r in csv.DictReader(open(mem), delimiter='\t') if r['rep'] in by]
with open(out, 'w') as f:
    w = csv.DictWriter(f, list(R[0].keys()), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(R + extra)
