"""Score of run.sh, same rule as score_tree.py (clone count + rooted shape). usage: python3 score.py "<trees>" > summary.txt"""
import sys, os, io, contextlib, collections
J = '/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads'; sys.path.insert(0, J)
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
S = [int(x) for x in (sys.argv[1].split() if len(sys.argv) > 1 else '1 20 29 10 24 28 5 9 22 36 77'.split())]
for F in (1, 5, 15):
    print(f'== genome x{F} ({F * .2:.0f} Gb, {F * 1000} SNVs): right of finished runs; last column = reads that only carry the smaller clone (siblings: 01) / only the bigger (10), per run')
    for s in S:
        o = [f'{s:3}']
        for a in ('lastweek_vaf100', 'lastweek_hp1', 'joint_vaf100', 'joint_hp1'):
            r = []
            for q in range(5):
                W = f'{T.D}g{F}/q{q}/s{s}'
                if not os.path.exists(f'{W}/tree/{a}.nwk'): continue
                t = T.tree(W, a); r.append(T.shape(t) in {T.shape(T.truth(W, 5)), T.shape(T.truth(W, 1))})
            o.append(f'{a} {sum(r)}/{len(r)}')
        x = []
        for q in range(5):
            W = f'{T.D}g{F}/q{q}/s{s}'
            if not os.path.exists(W + '/in/truth.tsv'): x.append('-'); continue
            tc = {r['mutation_id']: r['clone'] for r in T.tsv(W + '/in/truth.tsv')}; tr = T.tsv(W + '/in/truth_tree.tsv'); ccf = {r['clone']: float(r['true_ccf']) for r in tr}; par = {r['clone']: r['parent'] for r in tr}
            c = sorted(ccf, key=lambda c: -ccf[c]); a, b = (c[1], c[2]) if par[c[1]] == par[c[2]] else min(zip(c, c[1:]), key=lambda p: ccf[p[0]] - ccf[p[1]]); n = collections.Counter()
            for r in T.tsv(W + '/in/pairs.tsv'):
                i, j = tc.get(r['mutation_i']), tc.get(r['mutation_j']); v = [int(r[k]) for k in ('n11', 'n10', 'n01')]
                if (j, i) == (a, b): v = [v[0], v[2], v[1]]
                elif (i, j) != (a, b): continue
                n.update(dict(b11=v[0], b10=v[1], b01=v[2]))
            x.append(f"{n['b01']}/{n['b10']}/{n['b11']}")
        print('  '.join(o), '| 01/10/11', ' '.join(x))
