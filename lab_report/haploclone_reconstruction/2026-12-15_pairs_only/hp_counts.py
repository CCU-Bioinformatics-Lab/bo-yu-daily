"""Base-emission input that carries the HP information (2026-12-15): each SNV's ref/alt = the counts on its own haplotype,
copy number 1+0 (normal 1), so the expected VAF is CCF x purity, the haplotype resolution A1 uses. Lets "tree from HP" run
with a fixed cluster file (A1 refuses -c). SNVs with snv_hp NA keep their total counts and 1+1. usage: hp_counts.py data_hp.tsv out.tsv"""
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
cols = ['mutation_id', 'sample_id', 'ref_counts', 'alt_counts', 'major_cn', 'minor_cn', 'normal_cn', 'tumour_content']
with open(sys.argv[2], 'w', newline='') as f:
    w = csv.DictWriter(f, cols, delimiter='\t', extrasaction='ignore'); w.writeheader()
    for r in rows:
        h = r['snv_hp'].lower()
        if h in ('hp1', 'hp2'):
            r['ref_counts'], r['alt_counts'] = r[f'ref_{h}'], r[f'alt_{h}']
            r['major_cn'], r['minor_cn'], r['normal_cn'] = 1, 0, 1
        # snv_hp NA (no alt read on either HP): keep total counts at 1+1, as the HP pipeline does
        w.writerow(r)
