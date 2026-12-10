"""Outer loop 2, candidate 2 (surprise 6): pool seed groups o100+o200 (n~160 paired), exact McNemar per metric,
Holm correction over all (comparison x metric) tests. effect = |dB-A| >= 0.10*n and Holm-adjusted p < 0.05."""
import csv, math
D = '/bip8_disk/boyu114/autoexp_20261210b_data/abl'
K = ['compat_ok', 'count_ok', 'trunk_split', 'over', 'under', 'tree_exact']
def load(c):
    return {int(r['seed']): r for r in csv.DictReader(open(f'{D}/{c}/score.tsv'), delimiter='\t') if r['k_pre'] != 'NA'}
def mcn(b, c):
    n = b + c
    return 1.0 if n == 0 else min(1.0, 2 * sum(math.comb(n, i) for i in range(min(b, c) + 1)) / 2 ** n)
def pool(cfg):  # seeds 1xx and 2xx keep their own seed numbers -> distinct keys
    d = {}
    for g in ('o100', 'o200'): d.update(load(f'{cfg}_{g}'))
    return d
F = ['leak', 'rho', 'mt', 'nb', 'rl', 'cis']
comps = [('none', f'only_{f}') for f in F] + [('none', 'only_nb10')] + [('all', f'minus_{f}') for f in F] + [('none', 'prof')]
rows = []
for a, b in comps:
    A, B = pool(a), pool(b); S = sorted(set(A) & set(B)); n = len(S)
    for k in K:
        x = [int(A[s][k]) for s in S]; y = [int(B[s][k]) for s in S]
        bb = sum(i == 1 and j == 0 for i, j in zip(x, y)); cc = sum(i == 0 and j == 1 for i, j in zip(x, y))
        rows.append([a, b, n, k, sum(x), sum(y), mcn(bb, cc)])
m = len(rows); order = sorted(range(m), key=lambda i: rows[i][6]); adj = [0] * m; run = 0
for r, i in enumerate(order):
    run = max(run, min(1.0, (m - r) * rows[i][6])); adj[i] = run
print(f'tests={m}')
for (a, b, n, k, x, y, p), q in zip(rows, adj):
    eff = abs(y - x) >= 0.10 * n and q < 0.05
    if eff or p < 0.05: print(f'{a}->{b} n={n} {k} {x}->{y} p={p:.2g} holm={q:.2g}{"  EFFECT" if eff else ""}')
