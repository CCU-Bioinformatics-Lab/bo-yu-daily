"""Block-like unphasing probe (autoexp 20261211): a share F of SNVs (chosen by mutation id hash) lose ALL their HP tags
(real lines have fully unphased stretches, explore_1), the rest keep them. snv_hp -> NA for those. usage: phase_block.py F IN OUT"""
import csv, sys, zlib
f = float(sys.argv[1]); R = list(csv.DictReader(open(sys.argv[2]), delimiter='\t'))
for r in R:
    if (zlib.crc32(r['mutation_id'].encode()) % 1000) / 1000 < f:
        for k in ('ref', 'alt'):
            r[f'{k}_unphased'] = int(r[f'{k}_unphased']) + int(r[f'{k}_hp1']) + int(r[f'{k}_hp2']); r[f'{k}_hp1'] = 0; r[f'{k}_hp2'] = 0
        r['snv_hp'] = 'NA'
w = csv.DictWriter(open(sys.argv[3], 'w', newline=''), list(R[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(R)
