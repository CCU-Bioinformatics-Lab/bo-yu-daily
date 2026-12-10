#!/usr/bin/env python3
"""Share of SNV pairs (same PS, both with a carrying HP from >= 3 phased alt reads and >= 90% alt on it)
that sit on the same HP, by distance bin. Also SNV density (per Mb of bed) for co-occurrence."""
import gzip, csv, sys, bisect
for line in sys.argv[1:]:
    snv = []
    for r in csv.DictReader(gzip.open(f'/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/{line}.snv.tsv.gz', 'rt'), delimiter='\t'):
        a1, a2 = int(r['hp1_alt']), int(r['hp2_alt'])
        if a1 + a2 >= 3 and max(a1, a2) >= 0.9 * (a1 + a2) and r['ps'] != '.':
            snv.append((r['chrom'], int(r['pos']), r['ps'], 1 if a1 > a2 else 2))
    snv.sort()
    bins = [(0, 1000), (1000, 10000), (10000, 100000)]
    cnt = {b: [0, 0] for b in bins}
    for i, (c, p, ps, h) in enumerate(snv):
        j = i + 1
        while j < len(snv) and snv[j][0] == c and snv[j][1] - p < 100000:
            if snv[j][2] == ps:
                d = snv[j][1] - p
                for b in bins:
                    if b[0] <= d < b[1]:
                        cnt[b][0] += snv[j][3] == h; cnt[b][1] += 1
            j += 1
    print(line, len(snv), ' '.join(f'{b[0]//1000}-{b[1]//1000}kb:{cnt[b][0]/cnt[b][1]:.3f}(n={cnt[b][1]})' if cnt[b][1] else f'{b}:na' for b in bins))
