"""Trees still wrong in >= 3 of 5 runs after joint clustering + read-pair ordering (user 2026-12-19, slide joint-left). Per run: clusters in the clustering file,
clusters in the tree, result shape, reads between the two closest (line) or sibling (branch) TRUE clones: both / big only (10) / small only (01).
usage: python3 why_joint.py > why_joint.txt"""
import collections, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
left = [s for s in T.S if sum(T.R['joint', q, s][1] for q in range(5)) <= 2]
old = [s for s in T.S if sum(T.R['lastweek', q, s][1] for q in range(5)) <= 2]
print('last week wrong', len(old), 'still wrong', len(left), 'new wrong', sorted(set(left) - set(old)), 'solved', sorted(set(old) - set(left)))
tot = collections.defaultdict(collections.Counter)
for s in left:
    br = T.R['joint', 0, s][2]
    for q in range(5):
        W = f'{T.D}q{q}/s{s}'; tp = T.truth(W, 5); tc = {r['mutation_id']: r['clone'] for r in T.tsv(W + '/in/truth.tsv')}
        ccf = {r['clone']: float(r['true_ccf']) for r in T.tsv(W + '/in/truth_tree.tsv')}; n = collections.Counter(tc[r['mutation_id']] for r in T.tsv(W + '/work/a1.tsv'))
        c = sorted(tp, key=lambda c: -ccf[c])
        a, b = (c[1], c[2]) if br == 'branch' else min(zip(c, c[1:]), key=lambda x: ccf[x[0]] - ccf[x[1]])
        if q == 0: print(f'tree {s} {br}', [(ccf[x], n[x]) for x in c], 'pair', ccf[a], ccf[b], 'right', sum(T.R['joint', k, s][1] for k in range(5)), '/5')
        jc = T.tsv(W + '/joint_c.tsv'); key = [k for k in jc[0] if 'cluster' in k][0]
        pre = collections.defaultdict(collections.Counter)
        for r in jc: pre[r[key]][tc[r['mutation_id']]] += 1
        x = collections.Counter()
        for r in T.tsv(W + '/in/pairs.tsv'):
            i, j = tc.get(r['mutation_i']), tc.get(r['mutation_j']); v = [int(r[k]) for k in ('n11', 'n10', 'n01')]
            if (j, i) == (a, b): v = [v[0], v[2], v[1]]
            elif (i, j) != (a, b): continue
            x.update(dict(pairs=1, both=v[0], big_only=v[1], small_only=v[2]))
        R = T.R['joint', q, s]; tot[s].update(x)
        print('   ', q, 'OK' if R[1] else 'wrong', R[3], 'clusters', len(pre), '-> tree', len(T.tree(W, 'joint')), '| model tree', T.R['model', q, s][3], '|', dict(x), {k: dict(v.most_common(3)) for k, v in sorted(pre.items())})
for s in left: print(s, 'reads over 5 runs', dict(tot[s]))
