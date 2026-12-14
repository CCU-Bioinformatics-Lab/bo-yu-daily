"""Calibration: per-site artefact read rates from HG008 FPs (1+1, inside NIST smvar bed, not in NIST somatic truth).
Per site, phased reads only: major HP = the HP with more alt reads; rate_major = alt_major / reads on major HP, rate_minor =
alt_minor / reads on minor HP. Sites with < 10 phased reads on either HP are dropped.
usage: python3 fp_table.py COUNTS.tsv OUT.tsv  (COUNTS: hg008_ont_hp_counts_allcn.tsv style or calib/hg008_counts_vcf.py output)
Prints FP/TP and summary."""
import csv, gzip, bisect, sys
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
tp = fp = 0; out = []
for r in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    if r.get('cn_hp1', '1') != '1' or r.get('cn_hp2', '1') != '1': continue
    c, p = r['chrom'], int(r['pos'])
    if not inb(c, p): continue
    if (c, p) in truth: tp += 1; continue
    fp += 1
    a1, a2, r1, r2 = (int(r[k]) for k in ('alt_hp1', 'alt_hp2', 'ref_hp1', 'ref_hp2'))
    d1, d2 = a1 + r1, a2 + r2
    if d1 < 10 or d2 < 10: continue
    (am, dm), (an, dn) = ((a1, d1), (a2, d2)) if a1 >= a2 else ((a2, d2), (a1, d1))
    out.append((am / dm, an / dn))
with open(sys.argv[2], 'w') as f:
    f.write('rate_major\trate_minor\n'); [f.write(f'{a:.5f}\t{b:.5f}\n') for a, b in out]
both = sum(1 for a, b in out if b > 0)
print(f'TP {tp} FP {fp} FP/TP {fp/tp:.4f}; table sites {len(out)}; minor rate > 0: {both} ({both/len(out):.3f}); median major rate {sorted(a for a,_ in out)[len(out)//2]:.3f}')
