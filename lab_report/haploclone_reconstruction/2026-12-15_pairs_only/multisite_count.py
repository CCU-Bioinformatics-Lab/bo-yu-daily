"""How many SNVs could be on one read together with >=2 other somatic SNVs of the same HP (2026-12-15, user: 「同一條 read 跨 3 個以上
somatic 位點，試看看效果」). From diplosim.tsv positions (CHR, POS, ALLELE = HP): an SNV is 'in a pair' if another SNV of the same HP is
within read length L, 'in a triple' if a window of length L holds it and >= 2 others of the same HP. usage: python3 multisite_count.py"""
import csv, glob, statistics as st
F = '/bip8_disk/boyu114/feature_eval_20261212_data/'
for name, pat, L in (('20 kb, 5/Mb', F + 'pairs/s*/sim/diplosim.tsv', 20000), ('25 kb, 5/Mb', F + 'pairsonly_20261215/r25k/s*/sim/diplosim.tsv', 25000),
                     ('100 kb, 25/Mb', F + 'pairsonly_20261215/dense/s*/sim/diplosim.tsv', 100000)):
    p2, p3 = [], []
    for f in glob.glob(pat):
        by = {}
        for r in csv.DictReader(open(f), delimiter='\t'): by.setdefault((r['CHR'], r['ALLELE']), []).append(int(r['POS']))
        n = in2 = in3 = 0
        for v in by.values():
            v.sort(); n += len(v)
            for i, x in enumerate(v):
                near = [y for y in v if y != x and abs(y - x) < L]
                in2 += bool(near)
                # some window of length L containing x and >= 2 others: x plus two others within span < L
                in3 += any(sum(1 for y in v if s <= y < s + L) >= 3 for s in [y for y in v if x - L < y <= x])
        p2.append(100 * in2 / n); p3.append(100 * in3 / n)
    print(f'{name:14s} trees {len(p2)}  SNVs with a same-HP neighbour within L: {st.mean(p2):.1f}%  in a >=3-SNV window: {st.mean(p3):.2f}%')
