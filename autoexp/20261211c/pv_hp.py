"""PyClone-VI input from own-HP reads (autoexp 20261211c, T7): per SNV with an HP tag, ref/alt = reads of its own haplotype,
major_cn = that haplotype's copies in the majority segment state (seg_a<h>, >= 1), minor_cn = 0, normal_cn = 1;
SNVs without HP keep total reads and total CN. usage: pv_hp.py data_hp.tsv OUT"""
import csv, sys
R = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
with open(sys.argv[2], 'w') as f:
    f.write('mutation_id\tsample_id\tref_counts\talt_counts\tmajor_cn\tminor_cn\tnormal_cn\ttumour_content\n')
    for r in R:
        if r['snv_hp'] in ('HP1', 'HP2'):
            h = r['snv_hp'][-1]; ref, alt = r['ref_hp' + h], r['alt_hp' + h]
            maj, mnr, nn = max(1, int(r['seg_a' + h])), 0, 1
        else:
            ref, alt, maj, mnr, nn = r['ref_counts'], r['alt_counts'], r['major_cn'], r['minor_cn'], r['normal_cn']
        f.write(f"{r['mutation_id']}\t{r['sample_id']}\t{ref}\t{alt}\t{maj}\t{mnr}\t{nn}\t{r['tumour_content']}\n")
