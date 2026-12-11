"""Analysis-side stress test (not a simulator flag): a share S of pairs (hash of the pair ids) is turned into the trans
pattern a haplotype switch error would produce (the two SNVs then sit on different HPs, so no read carries both alts):
n11' = 0, n10' = n10 + n11, n01' = n01 + n11, n00 unchanged. usage: perturb_pairs.py IN_pairs.tsv OUT_pairs.tsv S"""
import csv, sys, zlib
src, out, S = sys.argv[1], sys.argv[2], float(sys.argv[3])
R = list(csv.DictReader(open(src), delimiter='\t'))
for r in R:
    if (zlib.crc32((r['mutation_i'] + r['mutation_j']).encode()) % 10000) / 10000 < S:
        n11 = int(r['n11']); r['n10'] = int(r['n10']) + n11; r['n01'] = int(r['n01']) + n11; r['n11'] = 0
w = csv.DictWriter(open(out, 'w', newline=''), list(R[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(R)
