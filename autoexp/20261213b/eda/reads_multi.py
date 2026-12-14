"""EDA (autoexp 20261213b): per long read, how many NIST v0.4 somatic SNVs (benchmark, SNV only) lie inside its aligned span.
usage: python3 reads_multi.py <bam> <label> <out_prefix>   (MAPQ>=20, primary only)"""
import sys, gzip, collections, pysam
from multiprocessing import Pool
V = "/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_somatic_tumornormal.vcf.gz"
bam, label, out = sys.argv[1:4]
snv = collections.defaultdict(list)
for l in gzip.open(V, "rt"):
    if l[0] == "#": continue
    f = l.split("\t")
    if len(f[3]) == 1 and len(f[4]) == 1: snv[f[0]].append(int(f[1]) - 1)

def chrom(c):
    import bisect
    pos = sorted(snv[c]); b = pysam.AlignmentFile(bam)
    seen = {}; per_snv_cov = {}
    for p in pos:
        n = 0
        for r in b.fetch(c, p, p + 1):
            if r.is_secondary or r.is_supplementary or r.mapping_quality < 20: continue
            n += 1
            k = (r.query_name, r.reference_start)
            if k in seen: continue
            s, e = r.reference_start, r.reference_end
            k_snv = bisect.bisect_left(pos, e) - bisect.bisect_left(pos, s)
            seen[k] = (k_snv, e - s)
        per_snv_cov[p] = n
    return c, list(seen.values()), per_snv_cov, pos

with Pool(16) as pool:
    res = pool.map(chrom, [c for c in snv if c in pysam.AlignmentFile(bam).references])
hist = collections.Counter(); spans = []; snv_on_k = collections.Counter(); nsnv = 0
for c, reads, cov, pos in res:
    for k, sp in reads: hist[min(k, 6)] += 1; spans.append(sp)
    nsnv += len(pos)
# per-SNV: max number of SNVs on any read covering it (recompute cheaply: second pass by read k)
spans.sort()
with open(out + ".txt", "w") as o:
    tot = sum(hist.values())
    o.write(f"{label}\tSNVs={nsnv}\treads_covering>=1_SNV={tot}\n")
    o.write("SNVs_in_read_span\treads\tshare\n")
    for k in sorted(hist): o.write(f"{k if k<6 else '6+'}\t{hist[k]}\t{hist[k]/tot:.4f}\n")
    q = lambda f: spans[int(f * (len(spans) - 1))]
    o.write(f"read_span_bp (reads covering>=1 SNV): median {q(.5)} p90 {q(.9)} p99 {q(.99)} max {spans[-1]}\n")
    # SNV-weighted: share of SNV-read incidences on reads with >=2, >=3 SNVs
    inc = {k: k * v for k, v in hist.items()}; ti = sum(inc.values())
    o.write(f"SNV-read incidences on reads with >=2 SNVs: {sum(v for k,v in inc.items() if k>=2)/ti:.4f}; >=3: {sum(v for k,v in inc.items() if k>=3)/ti:.4f}\n")
