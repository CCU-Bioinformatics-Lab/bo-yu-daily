"""Calibration (stage 1): HG008 ClairS T/N PASS SNVs with per-HP counts (lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/
hg008_ont_hp_counts_allcn.tsv), NIST CN 1+1 segments, inside the NIST smvar v0.4 bed; TP = in NIST somatic truth.
Reports per class: count, phased-alt share, alt on both HPs (each HP >= 1 phased alt), VAF; artefact/true ratio."""
import csv, gzip, bisect, collections, statistics as st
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
rows = list(csv.DictReader(open('/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv'), delimiter='\t'))
out = collections.defaultdict(list)
for r in rows:
    if r['cn_hp1'] != '1' or r['cn_hp2'] != '1': continue
    c, p = r['chrom'], int(r['pos'])
    if not inb(c, p): continue
    i = {k: int(v) for k, v in r.items() if k not in ('chrom', 'pos')}
    out['TP' if (c, p) in truth else 'FP'].append(i)
def summ(name, xs):
    alt = [x['alt_hp1'] + x['alt_hp2'] + x['alt_unphased'] for x in xs]
    dep = [alt[j] + xs[j]['ref_hp1'] + xs[j]['ref_hp2'] + xs[j]['ref_unphased'] for j in range(len(xs))]
    vaf = [a / d for a, d in zip(alt, dep) if d]
    ph = [x for x in xs if x['alt_hp1'] + x['alt_hp2'] > 0]
    both = [x for x in ph if x['alt_hp1'] > 0 and x['alt_hp2'] > 0]
    minor = sum(min(x['alt_hp1'], x['alt_hp2']) for x in ph); tot = sum(x['alt_hp1'] + x['alt_hp2'] for x in ph)
    lo = [v for v in vaf if v < 0.2]
    print(f'{name}: n {len(xs)}  VAF median {st.median(vaf):.2f}  VAF<0.2 {len(lo)}  phased-alt sites {len(ph)}  alt on both HPs {len(both)} ({len(both)/max(len(ph),1):.3f})  minor-HP alt share {minor/max(tot,1):.4f}  unphased alt share {sum(x["alt_unphased"] for x in xs)/max(sum(alt),1):.3f}')
    q = sorted(vaf); print('   VAF deciles', [round(q[int(len(q) * k / 10)], 2) for k in range(10)])
    lowx = [x for x, v in zip(xs, [a / d if d else 0 for a, d in zip(alt, dep)]) if v < 0.2 and x['alt_hp1'] + x['alt_hp2'] > 0]
    lb = [x for x in lowx if x['alt_hp1'] > 0 and x['alt_hp2'] > 0]
    print(f'   VAF<0.2 with phased alt: {len(lowx)}, alt on both HPs {len(lb)} ({len(lb)/max(len(lowx),1):.3f})')
summ('TP', out['TP']); summ('FP', out['FP'])
print(f"FP/TP {len(out['FP'])/len(out['TP']):.3f}")
