"""usage: python3 check_labels.py > check_labels.txt   Are the 'A' SNVs (in 7 clones, not in 3E4) really A? In regions where 3E4 itself lost a haplotype, trunk SNVs look the same."""
import collections, csv, glob
t = lambda p: list(csv.DictReader(open(p), delimiter='\t')); D = '/bip8_disk/boyu114/autoexp_runs/data/hg008_loss_run_20261222'; SIG = '../2026-12-22_hg008_loss_signal/tables/'
f = glob.glob('/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones/*/*/*/analysis/GRCh38/*/*/copy_number/HG008T-3E4.purple.segment.tsv')[0]
L = [(r['chromosome'], int(r['start']), int(r['end'])) for r in t(f) if int(r['bafCount']) >= 20 and float(r['minorAlleleCopyNumber']) < .5]; lost = lambda c, p: any(x[0] == c and x[1] <= int(p) <= x[2] for x in L)
print('draws: A-labelled SNVs, where 3E4 lost a haplotype / elsewhere: count, pooled own-haplotype VAF, SNVs with VAF 1')
for s in ('PacBio', 'ONT'):
    for d in range(3):
        g = collections.defaultdict(list)
        for x in t(f'{D}/{s}/d{d}/call/in/label.tsv'):
            if x['kind'] in ('A7', 'all8') and x['segment'] != 'loss': g[x['kind'], lost(x['chrom'], x['pos'])].append((int(x['own_alt']), int(x['own_all']), x['chrom']))
        print(' ', s, f'd{d}', {f"{k[0]} {'3E4 lost' if k[1] else 'elsewhere'}": (len(v), round(sum(a for a, _, _ in v) / sum(n for _, n, _ in v), 3), sum(a == n for a, n, _ in v), dict(collections.Counter(c for *_, c in v)) if k[0] == 'A7' else '') for k, v in sorted(g.items())})
print('previous report (S3), A_not3E4 SNVs: own-haplotype VAF where 3E4 lost a haplotype / elsewhere')
node = {(x['chrom'], x['pos']): x['node'] for x in t(SIG + 'cn11_sites.tsv')}
for s in ('PacBio', 'ONT', 'UL'):
    g = collections.defaultdict(list)
    for x in t(SIG + 'cn11_bulk_snv.tsv'):
        if x['set'] != s or node[x['chrom'], x['pos']] != 'A_not3E4': continue
        h = 'h1' if int(x['h1_alt']) >= int(x['h2_alt']) else 'h2'; a, n = int(x[h + '_alt']), int(x[h + '_alt']) + int(x[h + '_ref'])
        if n >= 10: g[lost(x['chrom'], x['pos'])].append((a, n))
    print(' ', s, {'3E4 lost' if k else 'elsewhere': (len(v), round(sum(a for a, _ in v) / sum(n for _, n in v), 3), 'median', sorted(a / n for a, n in v)[len(v) // 2]) for k, v in g.items()})
