"""Purity sweep, rules in README.md. Right = same clone count and rooted shape as truth() of score_tree.py (clones with >= 5, or any, seen SNVs).
Strict = the shape of the full tree, all 3 clones. usage: python3 score.py > summary.txt"""
import collections, contextlib, filecmp, io, os, sys
from math import comb
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + '/../2026-12-19_joint_same_reads')
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
X = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; F = [int(x) for x in open(H + '/../2026-12-20_joint_fresh50/seeds.txt').read().split()]
PS = [f'{i / 10:.1f}' for i in range(3, 11)]; B = {'original 50': T.S, 'fresh 50': F}; ALL = T.S + F; nm = lambda x: T.NAME.get(x, x); R = {}; info = {}
full = lambda W: {r['clone']: r['parent'] for r in T.tsv(W + '/in/truth_tree.tsv')}
for p in PS:
    for s in ALL:
        W = f'{X}purity{p}/s{s}'; tr = [T.truth(W, 5), T.truth(W, 1)]; sh = {T.shape(t) for t in tr}; fs = T.shape(full(W))
        info[p, s] = (sum(1 for _ in open(W + '/work/a1.tsv')) - 1, sh == {fs}, nm(fs))
        for a in ('rust_rule', 'rust_joint'):
            t = T.tree(W, a); R[a, p, s] = (T.shape(t) in sh, T.shape(t) == fs, len(t), nm(T.shape(t)))
for a in ('rust_rule', 'rust_joint'):
    print('==', a); print('purity', 'original/50', 'fresh/50', 'both/100', '| strict original fresh both', '| line/ branch/ right (strict)', '| clones found 2,3,4+', sep='\t')
    for p in PS:
        v = [sum(R[a, p, s][0] for s in S) for S in B.values()]; w = [sum(R[a, p, s][1] for s in S) for S in B.values()]; k = collections.Counter(min(R[a, p, s][2], 4) for s in ALL)
        z = [f"{sum(R[a, p, s][1] for s in ALL if info[p, s][2] == t)}/{sum(info[p, s][2] == t for s in ALL)}" for t in ('line', 'branch')]
        print(p, *v, sum(v), '|', *w, sum(w), '|', *z, '|', k[1], k[2], k[3], k[4], sep='\t')
    for p in PS: print(p, 'wrong as (strict)', dict(collections.Counter(f'{info[p, s][2]}->{R[a, p, s][3]}' for s in ALL if not R[a, p, s][1]).most_common(6)))
print('\npurity: mean seen SNVs, trees whose seen truth is not the full tree')
for p in PS: print(p, round(sum(info[p, s][0] for s in ALL) / 100), [s for s in ALL if not info[p, s][1]])
print('\nversus purity 1.0 (rule, strict), better : worse, two-sided sign test')
for p in PS[:-1]:
    u = sum(R['rust_rule', p, s][1] > R['rust_rule', '1.0', s][1] for s in ALL); d = sum(R['rust_rule', p, s][1] < R['rust_rule', '1.0', s][1] for s in ALL); m = u + d
    print(p, f'{u}:{d}', 'p %.2g' % min(1, 2 * sum(comb(m, i) for i in range(min(u, d) + 1)) / 2 ** m))
print('\nsmallest CCF gap vs right (rule, strict), both batches; gap = smallest difference between two clones')
for lo, hi in ((0, .05), (.05, .1), (.1, .2), (.2, 1)):
    g = {s: min(abs(x - y) for i, x in enumerate(c) for y in c[:i]) for s in ALL for c in [[float(r['true_ccf']) for r in T.tsv(f'{X}purity1.0/s{s}/in/truth_tree.tsv')]]}
    S = [s for s in ALL if lo <= g[s] < hi]; print(f'{lo}-{hi}', 'n', len(S), {p: sum(R['rust_rule', p, s][1] for s in S) for p in PS})
same = [filecmp.cmp(f'{X}purity1.0/s{s}/tree/{a}.{e}', f'{X}{d}/s{s}/tree/{a}.{e}', False) for d, S in (('q0', T.S), ('fresh0', F)) for s in S for a in ('rust_rule', 'rust_joint') for e in ('tsv', 'nwk')]
print('\npurity 1.0 output files identical to the program before the change:', sum(same), '/', len(same))
