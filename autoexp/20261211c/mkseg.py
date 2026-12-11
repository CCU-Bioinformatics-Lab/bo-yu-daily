"""Write segments_cn.tsv (one segment per distinct seg_* state, haploclone C4 format) and data_hp_seg.tsv (segment_id set)
from a data_hp.tsv with seg_a1 seg_a2 seg_b1 seg_b2 seg_phi. usage: mkseg.py IN_DIR"""
import csv, sys
I = sys.argv[1]; R = list(csv.DictReader(open(f'{I}/data_hp.tsv'), delimiter='\t')); ids = {}
for r in R:
    k = (r['seg_a1'], r['seg_a2'], r['seg_b1'], r['seg_b2'], r['seg_phi'])
    r['segment_id'] = ids.setdefault(k, f's{len(ids) + 1}')
with open(f'{I}/segments_cn.tsv', 'w') as f:
    f.write('segment_id\tsample_id\ta_hp1\ta_hp2\tb_hp1\tb_hp2\tphi\n')
    for k, s in ids.items(): f.write(f'{s}\tS1\t{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{k[4]}\n')
cols = list(R[0].keys())
w = csv.DictWriter(open(f'{I}/data_hp_seg.tsv', 'w', newline=''), cols, delimiter='\t'); w.writeheader(); w.writerows(R)
