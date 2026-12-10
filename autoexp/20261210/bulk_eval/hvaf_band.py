#!/usr/bin/env python3
"""Outer loop 3 candidate B probe: carrying-HP hVAF histogram in strictly balanced regions (nearby het HP1
share 0.45-0.55 and depth ratio within 20% of median), carrying-HP depth >= 20, homopolymer >= 4 next to
the SNV excluded. Is there a distinct 0.7-0.9 band (near-clonal subclone) separate from the hVAF=1 peak?"""
import gzip, csv, sys, pysam
fa = pysam.FastaFile('/big8_disk/ref/GRCh38_no_alt_analysis_set.fasta')
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'
def hp_len(c, p):
    s = fa.fetch(c, p - 6, p + 5).upper(); L = 0
    for side in (range(4, -1, -1), range(6, len(s))):
        run = 0; b = None
        for i in side:
            if b is None: b = s[i]
            if s[i] == b: run += 1
            else: break
        L = max(L, run)
    return L
bins = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.97, 1.01]
for line in sys.argv[1:]:
    rows = list(csv.DictReader(gzip.open(P + line + '.snv.tsv.gz', 'rt'), delimiter='\t'))
    rat = sorted(float(r['loc_tumor_depth']) / float(r['loc_normal_depth']) for r in rows if float(r['loc_normal_depth'] or 0) > 0)
    med = rat[len(rat) // 2]
    h = [0] * (len(bins) - 1)
    for r in rows:
        ln, lt = float(r['loc_normal_depth'] or 0), float(r['loc_tumor_depth'] or 0)
        h1, h2 = float(r['loc_hp1'] or 0), float(r['loc_hp2'] or 0)
        if ln <= 0 or h1 + h2 < 50 or not (0.45 <= h1 / (h1 + h2) <= 0.55) or abs(lt / ln / med - 1) > 0.2: continue
        a1, a2, r1, r2 = int(r['hp1_alt']), int(r['hp2_alt']), int(r['hp1_ref']), int(r['hp2_ref'])
        alt, d = (a1, a1 + r1) if a1 >= a2 else (a2, a2 + r2)
        if a1 + a2 < 3 or d < 20: continue
        if hp_len(r['chrom'], int(r['pos'])) >= 4: continue
        v = alt / d
        for i in range(len(bins) - 1):
            if bins[i] <= v < bins[i + 1]: h[i] += 1
    tot = sum(h) or 1
    print(line, tot, ' '.join(f'{bins[i]:.2f}-{bins[i+1]:.2f}:{h[i]/tot:.3f}' for i in range(len(h))))
