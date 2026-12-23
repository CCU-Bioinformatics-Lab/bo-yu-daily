"""usage: python3 retained.py > retained.txt   SNVs called in the bulk itself: on which haplotype are they, and how full is that haplotype?"""
import collections, csv
t = lambda p: list(csv.DictReader(open(p), delimiter='\t')); V = collections.defaultdict(dict)
for x in t('tables/bulk_call_hp.tsv'): V[x['chrom'], int(x['pos']), x['ref'], x['alt']][x['set']] = x
C = {(x['chrom'], int(x['pos']), x['ref'], x['alt']): x['kind'] for x in t('tables/clone_sites.tsv')}
for name, ch, a, b, keep, lost in (('chr18q', 'chr18', 28.5e6, 80e6, 'h2', 'h1'), ('chr7 lost in 7 clones', 'chr7', 62.9e6, 74.25e6, 'h1', 'h2'), ('chr7 lost in all 8', 'chr7', 77.9e6, 159.3e6, 'h1', 'h2')):
    S = {k: v for k, v in V.items() if k[0] == ch and a <= k[1] <= b}; f = lambda x, h: (int(x[h + '_alt']), int(x[h + '_alt']) + int(x[h + '_ref'])); print(f'{name}: {len(S)} bulk calls, {(b - a) / 1e6:.1f} Mb; haplotype lost in most cells = {lost}')
    cl = collections.defaultdict(list)
    for k, v in S.items():
        L, K = (tuple(map(sum, zip(*(f(v[s], h) for s in ('PacBio', 'ONT', 'UL'))))) for h in (lost, keep))
        c = 'too few phased reads' if L[1] < 3 or K[1] < 10 else 'only on lost HP, VAF >= 0.8' if L[0] >= .8 * L[1] and K[0] <= .05 * K[1] else 'only on lost HP, VAF 0.2-0.8' if L[0] >= .2 * L[1] and K[0] <= .05 * K[1] else 'on kept HP, VAF >= 0.8, none on lost HP' if K[0] >= .8 * K[1] and L[0] <= .1 * L[1] else 'on kept HP, VAF >= 0.8, also on lost HP' if K[0] >= .8 * K[1] else 'other'
        cl[c].append((k, v))
    for c, S2 in sorted(cl.items()):
        r = [f"{s} lost HP {sum(f(v[s], lost)[0] for _, v in S2)}/{sum(f(v[s], lost)[1] for _, v in S2)}, kept HP {sum(f(v[s], keep)[0] for _, v in S2)}/{sum(f(v[s], keep)[1] for _, v in S2)}" for s in ('PacBio', 'ONT', 'UL')]
        print(f'    {c}: {len(S2)} ({len(S2) / (b - a) * 1e6:.2f} per Mb) | in clones: {dict(collections.Counter(C.get(k, "none") for k, _ in S2))} |', ' | '.join(r))
