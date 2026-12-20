"""Rust port vs Python, same score as before. usage: python3 score.py > summary.txt"""
import contextlib, io, json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + '/../2026-12-19_joint_same_reads')
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
X = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; F = [int(x) for x in open(H + '/../2026-12-20_joint_fresh50/seeds.txt').read().split()]
part = lambda x, y: len(set(zip(x, y))) == len(set(x)) == len(set(y)); col = lambda p: {r['mutation_id']: r['cluster_id'] for r in T.tsv(p)}
for nm, d, S in (('original 50', 'q', T.S), ('fresh 50', 'fresh', F)):
    for new, old, cf, kp in (('rust_joint', 'joint_hp1', 'joint_c.tsv', 'kpath_joint.tsv'), ('rust_rule', 'rule_hp1', 'rule_c.tsv', 'kpath_rule.tsv')):
        R = {}; same = k_same = sh_same = 0; dlr = []; diff = []
        for q in range(5):
            for s in S:
                W = f'{X}{d}{q}/s{s}'; tr = [T.truth(W, 5), T.truth(W, 1)]; sh = {T.shape(t) for t in tr}; t = {a: T.tree(W, a) for a in (old, new)}
                for a in t: R[a, q, s] = T.shape(t[a]) in sh
                x, y = col(W + '/' + cf), col(f'{W}/tree/run_{new}.precluster_joint.tsv'); ids = sorted(x); u, v = [x[i] for i in ids], [y[i] for i in ids]
                same += part(u, v); k = len(set(u)) == len(set(v)); k_same += k; sh_same += T.shape(t[old]) == T.shape(t[new])
                st = json.load(open(f'{W}/tree/run_{new}/meta.json'))['settings']['precluster']['steps']
                dlr += [abs(a['lr'] - float(l.split('\t')[1])) for a, l in zip(st[:2], open(W + '/' + kp))]
                if not k or R[old, q, s] != R[new, q, s]: diff.append((q, s, f'K {len(set(u))}->{len(set(v))}', f'right {R[old, q, s]}->{R[new, q, s]}', 'p(2->3) %.3g' % (st[1]['p'] if len(st) > 1 else -1)))
        print(f'{nm} | {new} vs python {old} | same K {k_same}/250, same clusters {same}/250, same tree shape {sh_same}/250 | LR of the first two steps: differs > 0.1 in {sum(x > .1 for x in dlr)}/{len(dlr)}, max {max(dlr):.2f}')
        for a in (old, new): v = [sum(R[a, q, s] for s in S) for q in range(5)]; print('  ', a, v, sum(v), '>=3/5', sum(sum(R[a, q, s] for q in range(5)) >= 3 for s in S))
        print('   changed', diff)
t = sorted(float(l.split()[-1]) for l in open(H + '/time.log')); print('seconds per run, clustering + tree: median', round(t[len(t) // 2], 1), 'max', round(t[-1], 1), 'n', len(t))
