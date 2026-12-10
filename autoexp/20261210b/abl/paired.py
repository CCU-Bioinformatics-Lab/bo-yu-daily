"""Paired comparison of two ablation cfgs on seeds that ran in both (PROTOCOL (A)): for each metric, count in A, in B,
discordant pairs b (A=1,B=0) / c (A=0,B=1), exact two-sided McNemar p. 'effect' = |B-A| >= 0.10 * n and p < 0.05.
usage: paired.py A B [A2 B2 ...]"""
import csv, sys, math
D = '/bip8_disk/boyu114/autoexp_20261210b_data/abl'
K = ['compat_ok', 'count_ok', 'trunk_split', 'over', 'under', 'tree_exact']
def load(c):
    return {int(r['seed']) - int(r['seed']) // 100 * 100: r for r in csv.DictReader(open(f'{D}/{c}/score.tsv'), delimiter='\t') if r['k_pre'] != 'NA'}
def mcnemar(b, c):
    n = b + c
    if n == 0: return 1.0
    k = min(b, c); p = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * p)
args = sys.argv[1:]
for a, b in zip(args[::2], args[1::2]):
    A, B = load(a), load(b); S = sorted(set(A) & set(B)); n = len(S)
    out = []
    for k in K:
        x = [int(A[s][k]) for s in S]; y = [int(B[s][k]) for s in S]
        bb = sum(1 for i, j in zip(x, y) if i == 1 and j == 0); cc = sum(1 for i, j in zip(x, y) if i == 0 and j == 1)
        p = mcnemar(bb, cc); eff = abs(sum(y) - sum(x)) >= 0.10 * n and p < 0.05
        out.append(f"{k} {sum(x)}->{sum(y)}{' *' if eff else ''} (p={p:.3g})")
    print(f'{a} vs {b} [n={n}]: ' + '; '.join(out))
