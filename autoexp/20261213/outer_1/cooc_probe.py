"""P1 probe: HG008 ClairS T/N PASS SNVs in NIST CN 1+1 inside the NIST smvar bed; each call paired with the next call on the
same chromosome within 20 kb. Reads (MAPQ >= 20, primary) spanning both: n11 / n10 / n01 / n00 (alt/ref at each site, base
quality >= 10). Writes one row per pair; summary by class (TT, FF, TF). usage: python3 -I cooc_probe.py OUT.tsv [jobs]"""
import sys, csv, gzip, bisect, collections
from multiprocessing import Pool
import pysam
BAM = '/big8_disk/yungjen114/data/HG008/ONT/HG008.bam'
N = '/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_'
iv = {}
for l in open(N + 'all.bed'):
    f = l.split('\t'); iv.setdefault(f[0], []).append((int(f[1]), int(f[2])))
for c in iv: iv[c].sort()
sv = {c: [a for a, _ in v] for c, v in iv.items()}
def inb(c, p):
    if c not in iv: return False
    i = bisect.bisect_right(sv[c], p - 1) - 1
    return i >= 0 and p - 1 < iv[c][i][1]
truth = set()
for l in gzip.open(N + 'somatic_tumornormal.vcf.gz', 'rt'):
    if l[0] == '#': continue
    f = l.split('\t', 3); truth.add((f[0], int(f[1])))
cn11 = {(r['chrom'], int(r['pos'])) for r in csv.DictReader(open('/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv'), delimiter='\t') if r['cn_hp1'] == '1' and r['cn_hp2'] == '1'}
calls = collections.defaultdict(list)
for l in gzip.open('/bip8_disk/boyu114/hg008_clairs_ont/out/output.vcf.gz', 'rt'):
    if l[0] == '#': continue
    f = l.split('\t', 8)
    if f[6] != 'PASS' or len(f[3]) != 1 or len(f[4]) != 1: continue
    c, p = f[0], int(f[1])
    if (c, p) in cn11 and inb(c, p): calls[c].append((p, f[3], f[4], 'T' if (c, p) in truth else 'F'))
pairs = []
for c, v in calls.items():
    v.sort()
    for a, b in zip(v, v[1:]):
        if b[0] - a[0] <= 20000: pairs.append((c, a, b))
def one(x):
    c, a, b = x; bam = pysam.AlignmentFile(BAM)
    def base(read, pos):
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == pos - 1:
                if read.query_qualities[qp] < 10: return None
                return read.query_sequence[qp]
        return None
    n = [0, 0, 0, 0]
    for r in bam.fetch(c, a[0] - 1, a[0]):
        if r.mapping_quality < 20 or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if r.reference_end is None or r.reference_end < b[0]: continue
        x, y = base(r, a[0]), base(r, b[0])
        if x is None or y is None: continue
        xa, ya = x == a[2], y == b[2]
        if not xa and x != a[1]: continue
        if not ya and y != b[1]: continue
        n[(0 if xa else 2) + (0 if ya else 1)] += 1
    return (c, a[0], b[0], b[0] - a[0], ''.join(sorted(a[3] + b[3])), *n)
if __name__ == '__main__':
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 12) as p: res = p.map(one, pairs, chunksize=4)
    with open(sys.argv[1], 'w') as f:
        f.write('chrom\tpos_i\tpos_j\tdist\tclass\tn11\tn10\tn01\tn00\n'); [f.write('\t'.join(map(str, r)) + '\n') for r in res]
    by = collections.defaultdict(list)
    for r in res:
        n11, n10, n01 = r[5:8]
        if n11 + n10 + n01 >= 3: by[r[4]].append(n11 / (n11 + n10 + n01))
    for k, v in sorted(by.items()):
        v.sort(); print(k, 'pairs', len(v), 'alt-alt Jaccard median', round(v[len(v) // 2], 3), 'share >= 0.8', round(sum(x >= 0.8 for x in v) / len(v), 3))
    print('pairs by class', collections.Counter(r[4] for r in res))
