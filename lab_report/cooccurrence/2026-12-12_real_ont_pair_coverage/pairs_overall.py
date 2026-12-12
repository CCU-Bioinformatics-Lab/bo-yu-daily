"""Real ONT cell lines (2026-12-12): overall share of truth SNVs with a spanning-read pair, tree-consistent, with 10/01.
usage: python3 pairs_overall.py > overall.tsv"""
import gzip, csv
P = '/bip8_disk/boyu114/autoexp_20261211b_data/explore_1/pairs'; R = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk'
print('line\tSNV_total\twith_pair\tlegal\tlegal_10_01')
for L in ['H2009', 'H1437', 'HCC1954', 'HCC1937']:
    tot = sum(1 for _ in gzip.open(f'{R}/{L}.snv.tsv.gz', 'rt')) - 1
    anyp, legal, inf = set(), set(), set()
    for r in csv.DictReader(gzip.open(f'{P}/{L}.pairs.tsv.gz', 'rt'), delimiter='\t'):
        n = [int(r[k]) for k in ('N11', 'N10', 'N01', 'N00')]
        if sum(n) < 8: continue
        a, b = (r['chrom'], r['pos1']), (r['chrom'], r['pos2']); anyp |= {a, b}
        c = [x >= 2 for x in n[:3]]
        if all(c): continue
        legal |= {a, b}
        if c[1] or c[2]: inf |= {a, b}
    f = lambda s: f'{len(s)} ({len(s) / tot:.1%})'
    print(f'{L}\t{tot}\t{f(anyp)}\t{f(legal)}\t{f(inf)}')
