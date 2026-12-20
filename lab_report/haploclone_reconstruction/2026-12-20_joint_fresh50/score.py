"""Score of README.md: whole tree = same clone count and same rooted shape, truth() / tree() / shape() of score_tree.py. usage: python3 score.py > summary.txt"""
import collections, contextlib, io, os, sys
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../2026-12-19_joint_same_reads')
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
H = os.path.dirname(os.path.abspath(__file__)); D = '/bip8_disk/boyu114/autoexp_20261218_data/sets/fresh'; S = [int(x) for x in open(H + '/seeds.txt').read().split()]
ARMS = dict(A='lastweek_vaf100', B='joint_vaf100', C='joint_hp1', D='joint_vaf1'); R = {}; miss = []
for q in range(5):
    for s in S:
        W = f'{D}{q}/s{s}'; tr = [T.truth(W, 5), T.truth(W, 1)]; sh = {T.shape(t) for t in tr}; k = {len(t) for t in tr}; nm = lambda x: T.NAME.get(x, x)
        for a, f in ARMS.items():
            try: t = T.tree(W, f)
            except FileNotFoundError: miss.append((q, s, f)); R[a, q, s] = (0, 0, nm(T.shape(tr[0])), 'missing'); continue
            R[a, q, s] = (len(t) in k, T.shape(t) in sh, nm(T.shape(tr[0])), nm(T.shape(t)))
print('missing', len(miss), miss[:10]); n = lambda a, s: sum(R[a, q, s][1] for q in range(5))
for a in ARMS:
    print(a, ARMS[a], '| K right', [sum(R[a, q, s][0] for s in S) for q in range(5)], '| whole tree', [sum(R[a, q, s][1] for s in S) for q in range(5)], '| >=3/5', sum(n(a, s) >= 3 for s in S),
          '| wrong as', dict(collections.Counter(f'{R[a, q, s][2]}->{R[a, q, s][3]}' for q in range(5) for s in S if not R[a, q, s][1]).most_common(5)))
for x, y in (('C', 'B'), ('B', 'A'), ('C', 'A'), ('D', 'B'), ('C', 'D')):
    up = [s for s in S if n(x, s) > n(y, s)]; dn = [s for s in S if n(x, s) < n(y, s)]; m = len(up) + len(dn)
    print(f'{x} vs {y}: better {len(up)} worse {len(dn)} p {min(1, 2 * sum(comb(m, i) for i in range(min(len(up), len(dn)) + 1)) / 2 ** m):.2g} better', [(s, n(y, s), n(x, s)) for s in up], 'worse', [(s, n(y, s), n(x, s)) for s in dn])
