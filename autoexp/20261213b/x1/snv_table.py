"""X1 (autoexp 20261213b): annotate HG008 somatic SNVs for the clustering / multi-SNV-read study.
SNV set = NIST v0.4 benchmark SNVs (9,810) UNION 8-clone labelled SNVs (snv_classes_vaf0.25_qual20, class != low_qual).
Columns: chrom pos ref alt in_bench bench_hap(1/2/both/NA) vaf tcn label(pattern or '') cls context(5') tcw strand(C/G ref)
         segdup lowmap otherdiff trhomo notdifficult in_benchbed
usage: python3 snv_table.py <out.tsv>"""
import sys, gzip, bisect, collections, pysam

NIST = '/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/'
V = NIST + 'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_somatic_tumornormal.vcf.gz'
BBED = NIST + 'HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_all.bed'
LAB = '/bip8_disk/boyu114/main_work/lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_classes_vaf0.25_qual20.tsv'
FA = '/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta'
R = '/big8_disk/hung114/ONT_MRD/runs/20261130_SDI-0001/shared/resources/'
S = '/big8_disk/yungjen114/data/GIAB_stratifications_v3.6/GRCh38/'
BEDS = {'segdup': R + 'GRCh38_segdups.bed.gz', 'lowmap': R + 'GRCh38_lowmappabilityall.bed.gz',
        'otherdiff': S + 'OtherDifficult/GRCh38_allOtherDifficultregions.bed.gz',
        'trhomo': S + 'LowComplexity/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz',
        'notdifficult': R + 'GRCh38_notinalldifficultregions.bed.gz', 'in_benchbed': BBED}
COMP = str.maketrans('ACGTN', 'TGCAN')


def load_bed(p):
    d = collections.defaultdict(list)
    op = gzip.open if p.endswith('.gz') else open
    for l in op(p, 'rt'):
        if l[0] in '#t': continue
        f = l.split('\t'); d[f[0]].append((int(f[1]), int(f[2])))
    out = {}
    for c, iv in d.items():
        iv.sort(); m = []
        for s, e in iv:
            if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        out[c] = ([s for s, _ in m], [e for _, e in m])
    return out


def inside(b, c, p0):
    if c not in b: return 0
    st, en = b[c]; i = bisect.bisect_right(st, p0) - 1
    return int(i >= 0 and p0 < en[i])


snv = {}
for l in gzip.open(V, 'rt'):
    if l[0] == '#': continue
    f = l.rstrip('\n').split('\t')
    if len(f[3]) != 1 or len(f[4]) != 1: continue
    t = dict(zip(f[8].split(':'), f[10].split(':')))
    g = t['GT'].replace('/', '|').split('|')
    hap = 'both' if g == ['1', '1'] else '1' if g[0] == '1' else '2' if len(g) > 1 and g[1] == '1' else 'NA'
    snv[(f[0], int(f[1]))] = dict(ref=f[3], alt=f[4], in_bench=1, bench_hap=hap, vaf=t.get('VAF', '.'), tcn=t.get('TCN', '.'), label='', cls='')
for l in open(LAB):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'chrom' or f[5] == 'low_qual': continue
    k = (f[0], int(f[1]))
    if k not in snv:
        snv[k] = dict(ref=f[2], alt=f[3], in_bench=0, bench_hap='NA', vaf='.', tcn='.', label='', cls='')
    snv[k]['label'] = f[4]; snv[k]['cls'] = f[5]
beds = {k: load_bed(p) for k, p in BEDS.items()}
fa = pysam.FastaFile(FA)
with open(sys.argv[1], 'w') as o:
    cols = ['chrom', 'pos', 'ref', 'alt', 'in_bench', 'bench_hap', 'vaf', 'tcn', 'label', 'cls', 'context', 'tcw', 'strand'] + list(BEDS)
    o.write('\t'.join(cols) + '\n')
    for (c, p), d in sorted(snv.items(), key=lambda x: (x[0][0], x[0][1])):
        ctx = fa.fetch(c, p - 3, p + 2).upper()  # 2 bp each side
        ref, alt = d['ref'], d['alt']
        # pyrimidine-centred: C/T ref; strand = which ref base (C vs G) for kataegis coordination
        if ref in 'GA':
            pc = ctx[::-1].translate(COMP); pr, pa = ref.translate(COMP), alt.translate(COMP)
        else:
            pc, pr, pa = ctx, ref, alt
        tcw = int(pr == 'C' and pa in 'TG' and pc[1] == 'T' and pc[3] in 'AT')
        strand = 'C' if ref == 'C' else 'G' if ref == 'G' else '.'
        row = [c, p, ref, alt, d['in_bench'], d['bench_hap'], d['vaf'], d['tcn'], d['label'], d['cls'], f'{pc[1]}[{pr}>{pa}]{pc[3]}', tcw, strand]
        row += [inside(beds[k], c, p - 1) for k in BEDS]
        o.write('\t'.join(map(str, row)) + '\n')
