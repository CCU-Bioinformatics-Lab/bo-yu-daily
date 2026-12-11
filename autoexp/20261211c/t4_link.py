"""T4 (autoexp 20261211c): upper bound -- can same-read SNV pairs separate true clones whose CCFs are close (gap < GAP)?
For each such clone pair (X, Y): cross pairs (one SNV of X, one of Y, same HP, on one read set) from diplosim _pairs.tsv.
informative-branch: N11 == 0 and N10 >= 1 and N01 >= 1 (siblings); informative-nested: N11 >= 1 and (N10 == 0 xor N01 == 0)
with the other side >= 1. Separable if >= MINP informative pairs of the kind matching the truth.
usage: t4_link.py SIMDIR [...]"""
import csv, sys, collections
GAP, MINP = 0.15, 2
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
tot = collections.Counter()
for d in sys.argv[1:]:
    P = {r['Clone']: float(r['Proportion']) for r in tsv(f'{d}/diplosim_cloneprops.tsv') if r['Is_Normal'] != 'Yes'}
    par = {r['Child']: r['Parent'] for r in tsv(f'{d}/diplosim_treeedges.tsv') if r['Child'] in P}
    ch = collections.defaultdict(list)
    for c, p in par.items(): ch[p].append(c)
    T = sum(P.values()); sub = lambda c: P[c] + sum(sub(x) for x in ch[c]); ccf = {c: sub(c) / T for c in P}
    def anc(x, y):
        while y in par and par[y] in P:
            y = par[y]
            if y == x: return True
        return False
    sc = {}
    for r in tsv(f'{d}/truth/events.tsv'):
        if 'snv' in r['EVENTS'].split(','): sc[r['VAR_POS']] = r['CLONE']
    inf = collections.Counter()
    for r in tsv(f'{d}/diplosim_pairs.tsv'):
        x, y = sc.get(r['VAR_POS_I']), sc.get(r['VAR_POS_J'])
        if not x or not y or x == y: continue
        n11, n10, n01 = int(r['N11']), int(r['N10']), int(r['N01'])
        k = tuple(sorted((x, y)))
        if n11 == 0 and n10 >= 1 and n01 >= 1: inf[(k, 'br')] += 1
        elif n11 >= 1 and ((n10 == 0) != (n01 == 0)): inf[(k, 'nest')] += 1
    for x in P:
        for y in P:
            if x >= y or abs(ccf[x] - ccf[y]) >= GAP: continue
            rel = 'nest' if anc(x, y) or anc(y, x) else 'br'
            k = (x, y); tot[f'close_{rel}'] += 1
            if inf[(k, rel)] >= MINP: tot[f'sep_{rel}'] += 1
            if inf[(k, 'br' if rel == 'nest' else 'nest')] >= MINP: tot[f'wrong_{rel}'] += 1
print(dict(tot))
