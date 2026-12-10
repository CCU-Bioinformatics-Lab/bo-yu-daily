"""Per-line site lists for the real-side HP tables (autoexp 20261210).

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
VCF = '/big8_disk/mingen112/test_data/COLO829_R10/NYGC/COLO-829-NovaSeq--COLO-829BL-NovaSeq.snv.final.v6.annotated.primatives.vcf'  # 20261210b: COLO829 NYGC truth (plain VCF, no bed)
BED = f'{BM}/beds/{LINE}_orthogonal-tools-benchmark.bed'
PH = '/big8_disk/data/COLO829/ONT_R10/ClairS_v0_4_1/tmp/clair3_output/phased_output/tumor_phased_{c}.vcf.gz'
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
    b = None  # no bed for NYGC truth
    snv = {c: [] for c in CHROMS}
    n_raw = 0
    for l in open(VCF):
        if l[0] == '#':
            continue
        n_raw += 1
        f = l.split('\t', 8)
        if f[0] not in snv or f[6] != 'PASS' or len(f[3]) != 1 or len(f[4]) != 1:
            continue
        if False:
            continue
        snv[f[0]].append((int(f[1]), f[3].upper(), f[4].upper()))
    het = {}
    for c in CHROMS:
        sp = {p for p, _, _ in snv[c]}
        rows = []
        for l in gzip.open(PH.format(c=c), 'rt'):
            if l[0] == '#':
                continue
            f = l.rstrip('\n').split('\t')
            if f[6] != 'PASS' or len(f[3]) != 1 or len(f[4]) != 1:
                continue
            fmt = dict(zip(f[8].split(':'), f[9].split(':')))
            gt, ps = fmt.get('GT', ''), fmt.get('PS', '.')
            if gt not in ('0|1', '1|0') or ps in ('.', ''):
                continue
            p = int(f[1])
            if p in sp:
                continue
            al = (f[3].upper(), f[4].upper())
            rows.append((p, al[int(gt[0])], al[int(gt[2])], al[0], al[1], ps))
        het[c] = rows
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
