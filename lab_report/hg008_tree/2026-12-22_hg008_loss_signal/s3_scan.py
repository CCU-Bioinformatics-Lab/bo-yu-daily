"""usage: python3 s3_scan.py > s3_scan.txt   S3 (share of cells with the chr7 loss = CCF of the A clade?) and the genome scan of the bulk"""
import collections, csv, glob, random
t = lambda p: list(csv.DictReader(open(p), delimiter='\t')); random.seed(1); q = lambda v, a: sorted(v)[int(a * (len(v) - 1))]
def boot(v, f, n=2000): b = sorted(f(random.choices(v, k=len(v))) for _ in range(n)); return f'{f(v):.3f} ({b[n // 40]:.3f}-{b[-n // 40]:.3f})'
node = {(x['chrom'], x['pos']): x['node'] for x in t('tables/cn11_sites.tsv')}; own = collections.defaultdict(list)
for x in t('tables/cn11_bulk_snv.tsv'):
    a1, a2 = int(x['h1_alt']), int(x['h2_alt']); h = 'h1' if a1 >= a2 else 'h2'; a, n = int(x[h + '_alt']), int(x[h + '_alt']) + int(x[h + '_ref']); o = 'h2' if h == 'h1' else 'h1'
    if n >= 10: own[x['set'], node[x['chrom'], x['pos']]].append((a, n))
pool = lambda v: sum(a for a, _ in v) / sum(n for _, n in v)
print('S3  own-haplotype VAF of clade SNVs in bulk 1+1 regions, pooled (95% CI over SNVs) = CCF if purity 1')
for s in ('PacBio', 'ONT', 'UL'): print('   ', s, *(f'{k}: {boot(v, pool)}, {len(v)} SNVs, median {q([a / n for a, n in v], .5):.3f}' for k in ('main', 'A_not3E4', 'D_SC14_24_28_9', 'E_SC14_28') for v in [own[s, k]] if v), sep='\t')
W = [(int(x['hap1']), int(x['hap2']), x['set']) for x in t('tables/chr7_share.tsv') if 62909001 <= int(x['start']) <= 74244000 and int(x['hap1']) + int(x['hap2']) >= 20]
for s in ('PacBio', 'ONT', 'UL'): print('    cells with the chr7 loss = 1 - hap2 / hap1 reads:', s, boot([w for w in W if w[2] == s], lambda v: 1 - sum(b for _, b, _ in v) / sum(a for a, _, _ in v)))
cn = [l.rstrip('\n').split('\t') for l in open('/big8_disk/yungjen114/data/HG008/NIST/somatic-stvar-CNV_v0.6_20261006/GRCh38/GRCh38_HG008-T-V0.6_somatic-CNV_PASS.draftbenchmark.calls.bed')]
def cnat(c, a, b): v = {(x[4], x[5]) for x in cn if x[0] == c and int(x[1]) <= a and b <= int(x[2])}; return next(iter(v)) if len(v) == 1 else None
G = [(x['chrom'], int(x['start']), int(x['hap1']), int(x['hap2'])) for x in t('tables/genome_share.tsv') if int(x['hap1']) + int(x['hap2']) >= 50]
F = {f.split('HG008T-')[-1].split('.')[0]: f for f in glob.glob('/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones/*/*/*/analysis/GRCh38/*/*/copy_number/*.purple.segment.tsv')}
P = {c: [(r['chromosome'], int(r['start']), int(r['end']), float(r['minorAlleleCopyNumber'])) for r in t(f) if int(r['bafCount']) >= 20] for c, f in F.items()}
def lost(c, a): return tuple(sorted(k for k, v in P.items() if any(x[0] == c and x[1] <= a and a + 1e5 <= x[2] and x[3] < .5 for x in v)))
print('clone losses in the bulk (PacBio windows): lost in | Mb with windows | bulk minor-haplotype share'); by = collections.defaultdict(list)
for c, a, x, y in G: by[lost(c, a), c].append((x, y))
for (k, c), v in sorted(by.items(), key=lambda z: -len(z[1])):
    if 0 < len(k) < 8 and len(v) >= 4:
        s = [y / (x + y) for x, y in v]; h2 = sum(y for _, y in v) < sum(x for x, _ in v); print('   ', '+'.join(k), c, f'{len(v) / 2:.1f}', f"minor share {boot(v, lambda z: min(sum(x for x, _ in z), sum(y for _, y in z)) / sum(x + y for x, y in z))}", sep='\t')
print('runs of >= 4 windows (2 Mb) away from the benchmark copy numbers (expected share from hap1:hap2, difference > 0.03)'); run = []
def flush():
    if len(run) >= 4: x = sum(r[2] for r in run); y = sum(r[3] for r in run); print('   ', f'{run[0][0]}:{run[0][1] / 1e6:.1f}-{(run[-1][1] + 1e5) / 1e6:.1f}', 'hap1:hap2', run[0][4], f'hap2 share {y / (x + y):.3f}', f'windows {len(run)}', 'lost in clones: ' + ('+'.join(lost(run[0][0], run[len(run) // 2][1])) or 'none'), sep='\t')
    run.clear()
for c, a, x, y in G:
    k = cnat(c, a, a + 99999); d = None
    if k and '.' not in k and int(k[0]) + int(k[1]): e = int(k[1]) / (int(k[0]) + int(k[1])); d = y / (x + y) - e
    if d is None: continue
    sg = (d > .03) - (d < -.03)
    if run and (run[-1][0] != c or a - run[-1][1] > 1.6e6 or run[-1][5] != sg or run[-1][4] != k): flush()
    if sg: run.append((c, a, x, y, k, sg))
flush()
