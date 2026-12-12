"""Make a data_hp.tsv with the HP information removed (control arm, 2026-12-12): snv_hp NA, all reads unphased.
usage: strip_hp.py data_hp.tsv out.tsv"""
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t')); cols = list(rows[0])
with open(sys.argv[2], 'w', newline='') as f:
    w = csv.DictWriter(f, cols, delimiter='\t'); w.writeheader()
    for r in rows:
        r['snv_hp'] = 'NA'; r['ref_unphased'] = r['ref_counts']; r['alt_unphased'] = r['alt_counts']
        for c in ('ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2'): r[c] = 0
        w.writerow(r)
