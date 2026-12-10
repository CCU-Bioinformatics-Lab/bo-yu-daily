#!/usr/bin/env python3
"""Germline het overdispersion rho (method of moments) from <LINE>.germline_normal.tsv.gz.
Normal sample, no AF filter; sites with depth >= 20 and VAF in [0.15, 0.85] (drops hom/LOH sites).
rho = (Var(VAF) / mean(p(1-p)/n) - 1) / (n_eff - 1), solved per site group; reported with tumor value too."""
import gzip, csv, sys
def rho(rows, dk, ak):
    xs = []
    for r in rows:
        n = int(r[dk]); a = int(r[ak])
        if n >= 20 and 0.15 <= a / n <= 0.85:
            xs.append((a, n))
    if len(xs) < 100: return float('nan'), len(xs)
    p = sum(a for a, n in xs) / sum(n for a, n in xs)
    num = sum((a - n * p) ** 2 / (n * p * (1 - p)) for a, n in xs) / len(xs)  # = 1 + (n-1) rho on average
    nbar = sum(n for a, n in xs) / len(xs)
    return max(0.0, (num - 1) / (nbar - 1)), len(xs)
for line in sys.argv[1:]:
    rows = list(csv.DictReader(gzip.open(f'/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/{line}.germline_normal.tsv.gz', 'rt'), delimiter='\t'))
    rn, nn = rho(rows, 'normal_depth', 'normal_alt'); rt, nt = rho(rows, 'tumor_depth', 'tumor_alt')
    print(f'{line}\tnormal_rho={rn:.4f} (n={nn})\ttumor_rho={rt:.4f} (n={nt})')
