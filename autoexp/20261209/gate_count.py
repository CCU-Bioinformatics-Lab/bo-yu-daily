"""Attempt 19: number of high clusters for the gate: haplotype VAF > 0.85, counted only when at least two
such clusters exist and the second largest has >= 20 SNVs (else prints the count of qualifying clusters,
which is < 2). Usage: python3 gate_count.py haploclone.log"""
import re, sys
t = open(sys.argv[1]).read()
v = [float(x) for x in re.search(r'haplotype VAF \[([^\]]*)\]', t).group(1).split(',')]
n = [int(x) for x in re.search(r'sizes \[([^\]]*)\]', t).group(1).split(',')]
hi = sorted((s for r, s in zip(v, n) if r > 0.85), reverse=True)
print(len(hi) if len(hi) >= 2 and hi[1] >= 20 else min(len(hi), 1))
