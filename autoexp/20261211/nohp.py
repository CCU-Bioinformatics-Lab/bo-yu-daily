"""Control F0m2 (verify_1): same clusterer as F1m2 (mclust2.py) but no HP: set snv_hp to NA so every SNV uses total reads
and total CN. usage: nohp.py IN_TSV OUT_TSV"""
import csv, sys
R = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
for r in R: r['snv_hp'] = 'NA'
w = csv.DictWriter(open(sys.argv[2], 'w', newline=''), list(R[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(R)
