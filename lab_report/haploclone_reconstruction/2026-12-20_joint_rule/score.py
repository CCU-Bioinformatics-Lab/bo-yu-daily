"""Rule vs no rule, same score as before (clone count + rooted shape). usage: python3 score.py > summary.txt"""
import collections, contextlib, io, os, sys
from math import comb
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + '/../2026-12-19_joint_same_reads')
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
X = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; F = [int(x) for x in open(H + '/../2026-12-20_joint_fresh50/seeds.txt').read().split()]
for nm, d, S, old in (('original 50', 'q', T.S, {'joint_vaf100': 'joint'}), ('fresh 50', 'fresh', F, {})):
    R = {}; I = {}; part = [0, 0]
    for q in range(5):
        for s in S:
            W = f'{X}{d}{q}/s{s}'; tr = [T.truth(W, 5), T.truth(W, 1)]; sh = {T.shape(t) for t in tr}; k = {len(t) for t in tr}
            for a in ('joint_vaf100', 'rule_vaf100', 'joint_hp1', 'rule_hp1'): t = T.tree(W, old.get(a, a)); R[a, q, s] = (len(t) in k, T.shape(t) in sh, T.shape(t))
            I[q, s] = open(W + '/rule_info.txt').read().rstrip('\n').split('\t'); K0 = 1
            for l in open(W + '/kpath_joint.tsv'):
                f = l.split('\t')
                if float(f[3]) > .01: break
                K0 = int(f[0]) + 1
            part[0] += K0 == int(I[q, s][0]); c = lambda p: [r['cluster_id'] for r in T.tsv(W + p)]
            x, y = c('/joint_c.tsv'), c('/rule_c.tsv'); part[1] += len(set(zip(x, y))) == len(set(x)) == len(set(y))
    print('==', nm, '| K of the test same as before', part[0], '/ 250 | same clustering as before', part[1], '/ 250 | Kmin > true clones', sum(int(v[1]) > 3 for v in I.values()))
    print('forced runs (run, tree, K, right before -> after with joint ordering):', [(q, s, v[2], R['joint_hp1', q, s][1], R['rule_hp1', q, s][1]) for (q, s), v in I.items() if v[4] != '[]'])
    print('pairs / ref SNVs breaking the rule before', sum(int(v[5]) for v in I.values()), sum(int(v[6]) for v in I.values()), 'after', sum(int(v[7]) for v in I.values()), sum(int(v[8]) for v in I.values()))
    n = lambda a, s: sum(R[a, q, s][1] for q in range(5))
    for a in ('joint_vaf100', 'rule_vaf100', 'joint_hp1', 'rule_hp1'):
        print(a, '| K right', [sum(R[a, q, s][0] for s in S) for q in range(5)], '| whole tree', (v := [sum(R[a, q, s][1] for s in S) for q in range(5)]), sum(v), '| >=3/5', sum(n(a, s) >= 3 for s in S), 'left', [s for s in S if n(a, s) < 3])
    for x, y in (('rule_vaf100', 'joint_vaf100'), ('rule_hp1', 'joint_hp1')):
        up = [s for s in S if n(x, s) > n(y, s)]; dn = [s for s in S if n(x, s) < n(y, s)]; m = len(up) + len(dn)
        print(f'{x} vs {y}: better {len(up)} worse {len(dn)} p {min(1, 2 * sum(comb(m, i) for i in range(min(len(up), len(dn)) + 1)) / 2 ** m):.2g}', [(s, n(y, s), n(x, s)) for s in up], 'worse', [(s, n(y, s), n(x, s)) for s in dn])
