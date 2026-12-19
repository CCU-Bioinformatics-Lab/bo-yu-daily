"""Tree-step arms of tree_arms.sh, same score as score_tree.py. usage: python3 score_arms.py > summary_arms.txt"""
import collections, io, contextlib
from math import comb
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
R = dict(T.R); S = T.S
for c in ('joint', 'lastweek'):
    for x in ('hp100', 'vaf1', 'hp1'):
        for q in range(5):
            for s in S:
                W = f'{T.D}q{q}/s{s}'; t = T.tree(W, f'{c}_{x}'); tr = [T.truth(W, 5), T.truth(W, 1)]
                R[f'{c}_{x}', q, s] = (len(t) in {len(y) for y in tr}, T.shape(t) in {T.shape(y) for y in tr}, T.R['joint', q, s][2], T.NAME.get(T.shape(t), T.shape(t)))
n = lambda a, s: sum(R[a, q, s][1] for q in range(5))
for c in ('joint', 'lastweek'):
    for a in [c] + [f'{c}_{x}' for x in ('hp100', 'vaf1', 'hp1')] + (['model'] if c == 'joint' else []):
        up = [s for s in S if n(a, s) > n(c, s)]; dn = [s for s in S if n(a, s) < n(c, s)]; m = len(up) + len(dn)
        p = min(1, 2 * sum(comb(m, i) for i in range(min(len(up), len(dn)) + 1)) / 2 ** m)
        print(f"{a:16}", 'whole tree', [sum(R[a, q, s][1] for s in S) for q in range(5)], '>=3/5:', sum(n(a, s) >= 3 for s in S),
              {t: sum(R[a, q, s][1] for q in range(5) for s in S if R[a, q, s][2] == t) for t in ('line', 'branch')}, '| 1,20,29:', [n(a, s) for s in (1, 20, 29)], f'| vs {c} better {len(up)} {up} worse {len(dn)} {dn} p {p:.2g}')
        print(' ' * 17 + 'wrong as', dict(collections.Counter(f'{R[a, q, s][2]}->{R[a, q, s][3]}' for q in range(5) for s in S if not R[a, q, s][1]).most_common(4)), 'wrong >=3:', [s for s in S if n(a, s) <= 2])
