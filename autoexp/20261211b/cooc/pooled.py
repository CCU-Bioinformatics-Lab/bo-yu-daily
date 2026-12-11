#!/usr/bin/env python3
"""Pooled totals over scenarios x purities x offsets for one density, FC (or another feature in the density cfg) vs baselines
(base cfg), plus tree_exact McNemar. usage: pooled.py <scen glob e.g. '*wgd*'> <density> <offs glob e.g. '[23]00'> [FCfeat=FC]"""
import csv, glob, collections, sys
from math import comb
def bp(k, n):
    if n == 0: return 1.0
    k = min(k, n - k); return min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)
G = '/bip8_disk/boyu114/autoexp_20261211b_data/grid'
SC, D, OF = sys.argv[1], sys.argv[2], sys.argv[3]; FC = sys.argv[4] if len(sys.argv) > 4 else 'FC'
tot = collections.defaultdict(collections.Counter); pair = collections.defaultdict(lambda: [0, 0])
for W in glob.glob(f'{G}/cooc_{SC}_d{D}_o{OF}'):
    Wb = W.replace(f'_d{D}_', '_base_')
    try:
        S = {F: {r['seed']: r for r in csv.DictReader(open(f'{W if F == FC else Wb}/{F}/score.tsv'), delimiter='\t') if r['k_pre'] != 'NA'}
             for F in (FC, 'F0b', 'F1', 'F0m2', 'F1m2')}
    except FileNotFoundError:
        continue
    for s in S[FC]:
        if any(s not in S[F] for F in S): continue
        for F in S:
            r = S[F][s]; T = tot[F]; T['n'] += 1
            for c in ('count_ok', 'detect_ok', 'over', 'under', 'trunk_split', 'tree_exact'): T[c] += int(r[c])
            T['pure_all'] += sum(int(r[f'pure_{b}']) for b in ['lt0.2', '0.2-0.5', '0.5-0.8', 'ge0.8'])
        for F in ('F0b', 'F1', 'F0m2', 'F1m2'):
            a, b = int(S[FC][s]['tree_exact']), int(S[F][s]['tree_exact'])
            pair[F][0] += a and not b; pair[F][1] += b and not a
for F, T in tot.items(): print(f'd{D}\t{F}\t' + '\t'.join(f'{k} {v}' for k, v in T.items()))
for F, (x, y) in pair.items(): print(f'd{D}\ttree_exact {FC}-only {x} vs {F}-only {y}\tp {bp(x, x + y):.2g}')
