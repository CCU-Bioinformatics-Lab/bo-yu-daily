"""Close pair: read pairs between the two true clusters (same HP) summed over the genome, per tree-draw: total pairs, 11, 10 (older SNV alt, younger ref), 01.
Older = higher true CCF. usage: python3 analysis/pair_reads.py"""
import csv, collections
D = '/bip8_disk/boyu114/autoexp_20261221_data/sets'; tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for S in ['D1', 'D2', 'D3']:
    for row in tsv(f'sets/{S}.tsv'):
        out = []
        for r in range(3):
            I = f"{D}/{S}/s{row['seed']}/r{r}/in"; tc = {x['mutation_id']: x['clone'] for x in tsv(I + '/truth.tsv')}
            a, b = row['pair'].split('/'); ca, cb = [float(x) for x in row['ccf'].split('/')]
            old, young = (a, b) if ca >= cb else (b, a)
            c = collections.Counter()
            for p in tsv(I + '/pairs.tsv'):
                x, y = tc.get(p['mutation_i']), tc.get(p['mutation_j'])
                if {x, y} != {old, young}: continue
                n11, n10, n01 = int(p['n11']), int(p['n10']), int(p['n01'])
                if x == young: n10, n01 = n01, n10
                c['pairs'] += 1; c['11'] += n11; c['10'] += n10; c['01'] += n01
            out.append(f"{c['pairs']}p {c['11']}/{c['10']}/{c['01']}")
        print(S, row['seed'], row['kind'], row['ccf'], row['nsnv'], *out, sep='\t')
