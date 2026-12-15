"""Make a data_hp.tsv whose pre-clustering sees total VAF only (2026-12-15): every SNV labelled HP1 with HP1 counts = total
counts, HP2 counts 0. haploclone's pre-clustering then fits its binomial mixture + bootstrap K on total alt/depth (expectation
CCF/2 at 1+1, half the HP resolution); no HP information enters. usage: vaf_only.py data_hp.tsv out.tsv"""
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t')); cols = list(rows[0])
with open(sys.argv[2], 'w', newline='') as f:
    w = csv.DictWriter(f, cols, delimiter='\t'); w.writeheader()
    for r in rows:
        r['snv_hp'] = 'HP1'; r['ref_hp1'] = r['ref_counts']; r['alt_hp1'] = r['alt_counts']
        r['ref_hp2'] = r['alt_hp2'] = r['ref_unphased'] = r['alt_unphased'] = 0
        w.writerow(r)
