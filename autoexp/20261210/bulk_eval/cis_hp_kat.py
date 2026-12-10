#!/usr/bin/env python3
"""Outer loop 2 candidate C: same-HP share by distance after (a) removing kataegis-like clusters
(>= 6 consecutive SNVs with mean inter-mutation distance <= 1 kb, Nik-Zainal) and/or (b) a stricter
balance filter (nearby het HP1 share 0.45-0.55, >= 50 reads)."""
import gzip, csv, sys
def load(line):
    out = []
    for r in csv.DictReader(gzip.open(f'/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/{line}.snv.tsv.gz', 'rt'), delimiter='\t'):
        a1, a2 = int(r['hp1_alt']), int(r['hp2_alt']); h1, h2 = float(r['loc_hp1'] or 0), float(r['loc_hp2'] or 0)
        bal = h1 / (h1 + h2) if h1 + h2 >= 50 else None
        out.append((r['chrom'], int(r['pos']), r['ps'], (1 if a1 > a2 else 2) if a1 + a2 >= 3 and max(a1, a2) >= 0.9 * (a1 + a2) else 0, bal))
    out.sort(); return out
def kat_mask(snv):
    m = [False] * len(snv); i = 0
    while i < len(snv):
        j = i
        while j + 1 < len(snv) and snv[j + 1][0] == snv[i][0]:
            j += 1
        # within chromosome i..j: find runs of >= 6 with mean gap <= 1000
        k = i
        while k <= j:
            e = k
            while e + 1 <= j and snv[e + 1][1] - snv[e][1] <= 2000:
                e += 1
            if e - k + 1 >= 6 and (snv[e][1] - snv[k][1]) / (e - k) <= 1000:
                for t in range(k, e + 1): m[t] = True
            k = e + 1
        i = j + 1
    return m
def share(snv, keep):
    s = [x for x, kp in zip(snv, keep) if kp and x[3] and x[2] != '.']
    bins = [(0, 1000), (1000, 10000), (10000, 100000)]; cnt = {b: [0, 0] for b in bins}
    for i, (c, p, ps, h, _) in enumerate(s):
        j = i + 1
        while j < len(s) and s[j][0] == c and s[j][1] - p < 100000:
            if s[j][2] == ps:
                d = s[j][1] - p
                for b in bins:
                    if b[0] <= d < b[1]: cnt[b][0] += s[j][3] == h; cnt[b][1] += 1
            j += 1
    return ' '.join(f'{cnt[b][0]/cnt[b][1]:.3f}' if cnt[b][1] else 'na' for b in bins), len(s)
for line in sys.argv[1:]:
    snv = load(line); km = kat_mask(snv)
    loose = [x[4] is not None and 0.4 <= x[4] <= 0.6 for x in snv]
    strict = [x[4] is not None and 0.45 <= x[4] <= 0.55 for x in snv]
    print(line, f'kataegis SNV share {sum(km)/len(km):.3f}')
    for name, keep in [('loose', loose), ('loose-kat', [a and not b for a, b in zip(loose, km)]),
                       ('strict', strict), ('strict-kat', [a and not b for a, b in zip(strict, km)])]:
        r, n = share(snv, keep); print(f'   {name:11s} n={n:6d}  <1kb/1-10kb/10-100kb: {r}')
