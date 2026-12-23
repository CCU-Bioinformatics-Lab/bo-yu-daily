"""usage: python3 analyse.py > result.txt   criteria S1, S2 of README"""
import collections, csv, random
t = lambda p: list(csv.DictReader(open(p), delimiter='\t')); random.seed(1)
R = {'lost7': (62909001, 74244000), 'lost8': (77900000, 159286000), 'one_one': (7802001, 57989000)}; reg = lambda p: next(r for r, (a, b) in R.items() if a <= int(p) <= b)
W = [x for x in t('tables/chr7_share.tsv') if int(x['hap1']) + int(x['hap2']) >= 20]
print('S1  hap2 reads / phased reads (95% CI, bootstrap over windows)')
for s in ('PacBio', 'ONT', 'UL'):
    o = [s]
    for r in R:
        w = [(int(x['hap1']), int(x['hap2'])) for x in W if x['set'] == s and reg(x['start']) == r]; f = lambda v: sum(b for _, b in v) / sum(a + b for a, b in v)
        b = sorted(f(random.choices(w, k=len(w))) for _ in range(2000)); o.append(f'{r}: {f(w):.4f} ({b[50]:.4f}-{b[1949]:.4f}), {len(w)} windows, median {sorted(y / (x + y) for x, y in w)[len(w) // 2]:.4f}')
    print('   ', '\t'.join(o))
kind = {(x['chrom'], x['pos']): (x['kind'], x['region'], x['vaf_3E4']) for x in t('tables/chr7_sites.tsv')}; V = collections.defaultdict(dict)
for x in t('tables/chr7_bulk_snv.tsv'): V[x['chrom'], x['pos'], x['ref'], x['alt']][x['set']] = {k: int(x[k]) for k in x if k[:2] in ('h1', 'h2', 'un')}
print('S2  reads at SNVs, pooled: alt / all on each haplotype')
for g in (('3E4_only', 'lost7'), ('all8', 'lost7'), ('A7', 'lost7'), ('3E4_only', 'lost8'), ('A7', 'lost8'), ('3E4_only', 'one_one'), ('A7', 'one_one')):
    S = [v for k, v in V.items() if kind[k[:2]][:2] == g]; o = [f'{g[0]} in {g[1]}: {len(S)} SNVs']
    for s in ('PacBio', 'ONT', 'UL'):
        c = {k: sum(v[s][k] for v in S) for k in S[0][s]}; o.append(f"{s} hap1 {c['h1_alt']}/{c['h1_alt'] + c['h1_ref']}, hap2 {c['h2_alt']}/{c['h2_alt'] + c['h2_ref']}, no HP {c['un_alt']}/{c['un_alt'] + c['un_ref']}")
    print('   ', ' | '.join(o))
print('    each 3E4-only SNV in lost7: PacBio, ONT, UL as hap1 alt/all, hap2 alt/all'); ok = tot = 0
for k, v in sorted(V.items(), key=lambda q: int(q[0][1])):
    if kind[k[:2]][:2] != ('3E4_only', 'lost7'): continue
    f = lambda s: f"{v[s]['h1_alt']}/{v[s]['h1_alt'] + v[s]['h1_ref']} {v[s]['h2_alt']}/{v[s]['h2_alt'] + v[s]['h2_ref']}"; g = v['PacBio']['h2_alt'] >= 2 and v['ONT']['h2_alt'] + v['UL']['h2_alt'] >= 1; ok += g; tot += 1
    print('   ', k[1], k[2] + '>' + k[3], 'VAF in 3E4', kind[k[:2]][2], '|', f('PacBio'), '|', f('ONT'), '|', f('UL'), '|', 'seen' if g else '')
print(f'    SNVs with >= 2 PacBio and >= 1 ONT / UL alt reads on hap2: {ok}/{tot}')
