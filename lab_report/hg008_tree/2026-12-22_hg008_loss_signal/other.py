"""usage: python3 other.py chr:start-end ...   per region: copy number (major+minor) in each clone (PURPLE, longest overlapping segments) and in the bulk (PacBio reads per window relative to chr7 1+1, split by haplotype)"""
import collections, csv, glob, sys
t = lambda p: list(csv.DictReader(open(p), delimiter='\t')); med = lambda v: sorted(v)[len(v) // 2]
F = {f.split('HG008T-')[-1].split('.')[0]: f for f in glob.glob('/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones/*/*/*/analysis/GRCh38/*/*/copy_number/*.purple.segment.tsv')}
G = [(x['chrom'], int(x['start']), int(x['hap1']), int(x['hap2']), int(x['none'])) for x in t('tables/genome_share.tsv') if int(x['hap1']) + int(x['hap2']) >= 50]
base = med([x + y + z for c, a, x, y, z in G if c == 'chr7' and 8e6 < a < 57e6])
for r in sys.argv[1:]:
    ch, x = r.split(':'); a, b = (float(v) * 1e6 for v in x.split('-')); o = []
    for c in '3E4 SC6 2D6 2E6 SC14 SC28 SC24 SC9'.split():
        w = collections.Counter()
        for s in t(F[c]):
            l = min(b, int(s['end'])) - max(a, int(s['start']))
            if s['chromosome'] == ch and l > 0 and int(s['bafCount']) >= 20: w[round(float(s['majorAlleleCopyNumber'])), max(0, round(float(s['minorAlleleCopyNumber'])))] += l
        o.append(f"{c} " + (' '.join(f'{k[0]}+{k[1]}({v / sum(w.values()):.0%})' for k, v in w.most_common(2)) if w else '-'))
    v = [g for g in G if g[0] == ch and a <= g[1] < b]; h1, h2 = sum(g[2] for g in v), sum(g[3] for g in v); T = 2 * med([g[2] + g[3] + g[4] for g in v]) / base if v else 0
    print(r, f'bulk: total {T:.2f}, hap1 {T * h1 / (h1 + h2):.2f}, hap2 {T * h2 / (h1 + h2):.2f} ({len(v)} windows)' if v else 'no windows', '|', '; '.join(o))
