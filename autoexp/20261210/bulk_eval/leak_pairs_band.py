#!/usr/bin/env python3
"""User note 16:45: are ref reads on the carrying HP real HP1 (non-mutated) molecules or per-site errors?
For pairs of clonal SNVs (hVAF >= 0.9 on carrying HP, same PS, same carrying HP, <10 kb), reads covering
both: discordant reads (alt at one, ref at the other) vs alt-alt. Per-site independent errors give
discordant / (alt-alt + discordant) ~ leak_i + leak_j; real non-mutated molecules give ~0 discordance
(they are ref at both)."""
import gzip, csv, sys
import os
LO, HI = float(os.environ.get('LO', '0.9')), float(os.environ.get('HI', '1.01'))
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'
for line in sys.argv[1:]:
    info = {}
    for r in csv.DictReader(gzip.open(P + line + '.snv.tsv.gz', 'rt'), delimiter='\t'):
        a1, a2, r1, r2 = int(r['hp1_alt']), int(r['hp2_alt']), int(r['hp1_ref']), int(r['hp2_ref'])
        if a1 + a2 < 5: continue
        alt, ref, h = (a1, r1, 1) if a1 >= a2 else (a2, r2, 2)
        h_ = alt / (alt + ref) if alt + ref else 0
        if alt + ref < 15 or not (LO <= h_ < HI): continue
        info[(r['chrom'], r['pos'])] = (r['ps'], h, ref / (alt + ref))
    aa = dis = 0; leak = []
    for r in csv.DictReader(gzip.open(P + line + '.pairs.tsv.gz', 'rt'), delimiter='\t'):
        a = info.get((r['chrom'], r['pos1'])); b = info.get((r['chrom'], r['pos2']))
        if not a or not b or a[0] != b[0] or a[1] != b[1] or a[0] == '.': continue
        x, y, z = int(r['n_alt_alt']), int(r['n_alt_ref']), int(r['n_ref_alt'])
        aa += x; dis += y + z; leak.append(a[2] + b[2])
    if aa:
        print(f'{line}: pairs {len(leak)}  discordant/(aa+dis) = {dis/(aa+dis):.4f}   expected if per-site error (mean leak_i+leak_j) = {sum(leak)/len(leak):.4f}')
