"""Why last week's method (HP clustering + read-pair ordering) gets a tree wrong (user 2026-12-19, slide hp-merged). q0-q4, same score as score_tree.py.
For every wrong run: clustering wrong = the clustering FILE already has the wrong count; otherwise the tree step is wrong. usage: python3 why_lastweek.py > why_lastweek.txt"""
import collections, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
def info(q, s):
    W = f'{T.D}q{q}/s{s}'; tp = T.truth(W, 5); ks = {len(T.truth(W, m)) for m in (1, 5)}
    tc = {r['mutation_id']: r['clone'] for r in T.tsv(W + '/in/truth.tsv')}; ccf = {r['clone']: float(r['true_ccf']) for r in T.tsv(W + '/in/truth_tree.tsv')}
    pc = T.tsv(W + '/work/run_hpr1.precluster.tsv'); key = [k for k in pc[0] if 'cluster' in k][0]
    n = collections.Counter(tc[r['mutation_id']] for r in T.tsv(W + '/work/a1.tsv'))
    def table(rows, key):
        c = collections.defaultdict(collections.Counter)
        for r in rows: c[r[key]][tc[r['mutation_id']]] += 1
        return c
    return tp, ks, ccf, n, table(pc, key), table(T.tsv(f'{W}/tree/lastweek.tsv'), 'clone_id'), T.tree(W, 'lastweek')
cat = collections.Counter(); trees = []
for s in T.S:
    bad = [q for q in range(5) if not T.R['lastweek', q, s][1]]
    if not bad: continue
    L = []
    for q in bad:
        tp, ks, ccf, n, pre, post, t = info(q, s)
        kp = len(pre); c = 'cluster-merged' if kp < min(ks) else 'cluster-split' if kp > max(ks) else 'tree-drops-cluster' if len(t) < min(ks) else 'tree-adds' if len(t) > max(ks) else 'shape'
        cat[c, T.R['lastweek', q, s][2]] += 1; L.append((q, c, T.R['lastweek', q, s][3], dict(sorted((k, dict(v.most_common(3))) for k, v in pre.items()))))
    print(f"tree {s} {T.R['lastweek', 0, s][2]} wrong {len(bad)}/5 joint right {sum(T.R['joint', q, s][1] for q in range(5))}/5 | clones", {c: (p, ccf[c], n[c]) for c, p in tp.items()})
    for x in L: print('   ', *x)
    if len(bad) >= 3: trees.append((s, T.R['lastweek', 0, s][2], collections.Counter(x[1] + ':' + x[2] for x in L).most_common()))
print('runs', dict(cat)); print(len(trees), 'trees wrong >= 3 of 5')
for t in trees: print(*t)
