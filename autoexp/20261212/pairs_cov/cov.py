#!/usr/bin/env python3
"""Pair coverage of merged clone pairs (2026-12-12). For every Q8 tree with fewer clusters than true clones, take true clone
pairs (a, b) whose majority cluster is the same (as ubound.py). Count read-pair rows (same HP, both SNVs on one read) linking an
a-SNV and a b-SNV, and rows with separating reads (n10 + n01 > 0: a read carries one mutation but not the other, impossible if a
and b were one clone on a 1-copy HP). usage: cov.py"""
import csv, glob, collections
G = '/bip8_disk/boyu114/pairs_cov_20261212_data/grid'
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
out = []; ntree = nund = 0; tree_all = collections.Counter()
for I in sorted(glob.glob(f'{G}/*/in*')):
    try: cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f'{I}/Q8.tsv')}
    except Exception: continue
    ntree += 1
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
    par = {r['clone']: r['parent'] for r in tsv(f'{I}/truth_tree.tsv')}
    ccf = {r['clone']: float(r['true_ccf']) for r in tsv(f'{I}/truth_tree.tsv')}
    bt = collections.defaultdict(collections.Counter)
    for m, k in cl.items():
        if m in tc: bt[tc[m]][k] += 1
    if len(set(cl.values())) >= len(bt): continue
    nund += 1
    maj = {t: x.most_common(1)[0][0] for t, x in bt.items()}
    def anc(x, y):  # x ancestor of y
        while y in par and par[y] != 'root':
            y = par[y]
            if y == x: return True
        return False
    link = collections.defaultdict(lambda: [0, 0, 0, 0])  # rows, rows with sep>=1, rows with sep>=3, reads
    for r in tsv(f'{I}/pairs.tsv'):
        a, b = tc.get(r['mutation_i']), tc.get(r['mutation_j'])
        if a is None or b is None or a == b: continue
        k = tuple(sorted((a, b))); sep = int(r['n10']) + int(r['n01'])
        L = link[k]; L[0] += 1; L[1] += sep >= 1; L[2] += sep >= 3; L[3] += int(r['n11']) + sep
    ts = sorted(bt); allsep = True; anypair = False
    for i in range(len(ts)):
        for j in range(i + 1, len(ts)):
            a, b = ts[i], ts[j]
            if maj[a] != maj[b]: continue
            anypair = True
            rel = 'anc' if anc(a, b) or anc(b, a) else 'sib'
            L = link[(a, b)]
            out.append((I.split('/')[-2], I.split('/')[-1], a, b, rel, round(abs(ccf[a] - ccf[b]), 3), sum(bt[a].values()), sum(bt[b].values()), *L))
            allsep &= L[1] > 0
    if anypair: tree_all[allsep] += 1
with open('/bip8_disk/boyu114/main_work/autoexp/20261212/pairs_cov/merged_pairs.tsv', 'w') as f:
    f.write('cell\ttree\ta\tb\trel\tdccf\tn_a\tn_b\tpair_rows\trows_sep1\trows_sep3\treads\n')
    for o in out: f.write('\t'.join(map(str, o)) + '\n')
n = len(out)
def frac(cond, sub=None):
    S = [o for o in out if sub is None or sub(o)]
    return f'{sum(1 for o in S if cond(o))}/{len(S)}'
print(f'trees {ntree}, under-split {nund}, merged clone pairs {n}')
print('any linking pair row      ', frac(lambda o: o[8] > 0))
print('>=1 row with separating rd', frac(lambda o: o[9] > 0))
print('>=1 row with >=3 sep reads', frac(lambda o: o[10] > 0))
for rel in ('anc', 'sib'): print(f'  {rel}: sep>=1', frac(lambda o: o[9] > 0, lambda o, r=rel: o[4] == r))
for c in ('c100', 'c40'): print(f'  {c}: sep>=1', frac(lambda o: o[9] > 0, lambda o, c=c: f'_{c}_' in f'_{o[0]}'.replace('e_', '')))
small = lambda o: o[5] < 0.1
print('  dCCF<0.1: sep>=1', frac(lambda o: o[9] > 0, small), '; dCCF>=0.1:', frac(lambda o: o[9] > 0, lambda o: not small(o)))
import statistics as st
print('median linking rows per merged pair', st.median([o[8] for o in out]) if out else 0)
print(f'under-split trees where every merged pair has separating reads: {tree_all[True]}/{sum(tree_all.values())}')
