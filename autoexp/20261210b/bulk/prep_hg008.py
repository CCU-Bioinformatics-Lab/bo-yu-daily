"""[autoexp 20261210b: HG008 version - truth = NIST v0.4 somatic SNVs in the benchmark bed, hets = NIST HG008-N phased
(assembly-based, whole chromosome: PS = chrom)] Per-line site lists for the real-side HP tables (autoexp 20261210).

Usage (repo root): python3 autoexp/20261210/bulk/prep.py LINE
Writes WORK/<LINE>/<chrom>.sites.tsv with one row per site to pile up:
  pos  kind  ref  alt  hp1_base  hp2_base  ps  germ_sample
  kind S = truth somatic SNV (single base, PASS, inside the benchmark bed, chr1-22,X)
  kind H = phased germline het SNP (ClairS tumor-phased clair3, PASS, GT 0|1 or 1|0, PS set,
           single base, not at a truth SNV position); germ_sample=1 for the ~100k random sample (seed 1)
and WORK/<LINE>/<chrom>.pos (chrom<TAB>pos for samtools mpileup -l).
"""
import bisect
import gzip
import random
import sys
from pathlib import Path

LINE = sys.argv[1]
WORK = Path('/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/work') / LINE
CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX']
BM = '/big8_disk/Google_somatic_data/benchmarking/orthogonal-tools-benchmark'
NI = '/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_'
VCF = NI + 'somatic_tumornormal.vcf.gz'
BED = NI + 'all.bed'
PH = NI + 'full_tumornormal.vcf.gz'
N_GERM = 100_000


def bed():
    iv = {}
    for l in open(BED):
        f = l.split('\t')
        iv.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    out = {}
    for c, v in iv.items():
        v.sort()
        out[c] = ([s for s, _ in v], [e for _, e in v])
    return out


def inbed(b, c, pos1):
    if c not in b:
        return False
    st, en = b[c]
    i = bisect.bisect_right(st, pos1 - 1) - 1
    return i >= 0 and pos1 - 1 < en[i]


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    b = bed()
    snv = {c: [] for c in CHROMS}
    n_raw = 0
    for l in gzip.open(VCF, 'rt'):
        if l[0] == '#':
            continue
        n_raw += 1
        f = l.split('\t', 8)
        if f[0] not in snv or len(f[3]) != 1 or len(f[4]) != 1:  # NIST v0.4: FILTER is '.'
            continue
        if not inbed(b, f[0], int(f[1])):
            continue
        snv[f[0]].append((int(f[1]), f[3].upper(), f[4].upper()))
    het = {c: [] for c in CHROMS}
    sp = {c: {p for p, _, _ in snv[c]} for c in CHROMS}
    for l in gzip.open(PH, 'rt'):
        if l[0] == '#':
            continue
        f = l.rstrip('\n').split('\t')
        c = f[0]
        if c not in het or len(f[3]) != 1 or len(f[4]) != 1:
            continue
        gt = f[9].split(':')[0]  # HG008-N
        if gt not in ('0|1', '1|0'):
            continue
        p = int(f[1])
        if p in sp[c]:
            continue
        al = (f[3].upper(), f[4].upper())
        het[c].append((p, al[int(gt[0])], al[int(gt[2])], al[0], al[1], c))
    allh = [(c, i) for c in CHROMS for i in range(len(het[c]))]
    pick = set(random.Random(1).sample(allh, min(N_GERM, len(allh))))
    for c in CHROMS:
        recs = [(p, 'S', r, a, '.', '.', '.', 0) for p, r, a in snv[c]]
        recs += [(p, 'H', r, a, h1, h2, ps, int((c, i) in pick))
                 for i, (p, h1, h2, r, a, ps) in enumerate(het[c])]
        recs.sort()
        with open(WORK / f'{c}.sites.tsv', 'w') as o:
            for r in recs:
                o.write('\t'.join(map(str, r)) + '\n')
        with open(WORK / f'{c}.pos', 'w') as o:
            for r in recs:
                o.write(f'{c}\t{r[0]}\n')
    print(LINE, 'raw_vcf_records', n_raw, 'snv_kept', sum(len(v) for v in snv.values()),
          'phased_hets', len(allh), 'germ_sample', len(pick), flush=True)


if __name__ == '__main__':
    main()
