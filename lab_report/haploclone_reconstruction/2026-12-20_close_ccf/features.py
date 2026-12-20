"""Close-CCF trees (two clones next to each other on one lineage, gap < 0.10): what separates the solved from the unsolved ones? Original 50 (q0-q4) and fresh 50 (fresh0-4).
Per tree, mean of 5 runs: gap, SNVs per clone, read pairs across the two clones, reads both (11) / older only (10) on them, joint LR for 2 -> 3 clusters and
its bootstrap threshold, right counts. Control without pairs: kpath_joint_nopair.tsv (NOPAIR=1, run.sh). usage: python3 features.py > features.txt"""
import collections, contextlib, io, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + '/../2026-12-19_joint_same_reads')
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
X = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; F = [int(x) for x in open(H + '/../2026-12-20_joint_fresh50/seeds.txt').read().split()]
rows = []
for batch, S, dirs, arms in (('old', T.S, 'q', ('lastweek', 'joint', 'joint_hp1')), ('new', F, 'fresh', ('lastweek_vaf100', 'joint_vaf100', 'joint_hp1'))):
    for s in S:
        W0 = f'{X}{dirs}0/s{s}'; tr = T.tsv(W0 + '/in/truth_tree.tsv'); ccf = {r['clone']: float(r['true_ccf']) for r in tr}; par = {r['clone']: r['parent'] for r in tr}
        c = sorted(ccf, key=lambda x: -ccf[x]); kids = collections.Counter(par.values())
        line = all(kids[x] <= 1 for x in ccf)
        a, b = min(zip(c, c[1:]), key=lambda x: ccf[x[0]] - ccf[x[1]])
        if ccf[a] - ccf[b] >= .10: continue
        anc = {}
        rel = 'line' if par[b] == a or (par[b] in par and par[par[b]] == a) else 'sib'; trunk = ccf[a] > .999
        z = collections.Counter(); lr = []; th = []; ok = [0, 0, 0]; k3 = 0; pv = []
        for q in range(5):
            W = f'{X}{dirs}{q}/s{s}'; tc = {r['mutation_id']: r['clone'] for r in T.tsv(W + '/in/truth.tsv')}; seen = {r['mutation_id'] for r in T.tsv(W + '/work/a1.tsv')}
            n = collections.Counter(tc[m] for m in seen); z.update(na=n[a], nb=n[b])
            for r in T.tsv(W + '/in/pairs.tsv'):
                i, j = r['mutation_i'], r['mutation_j']
                if i not in seen or j not in seen: continue
                v = [int(r[k]) for k in ('n11', 'n10', 'n01')]
                if (tc[i], tc[j]) == (b, a): v = [v[0], v[2], v[1]]
                elif (tc[i], tc[j]) != (a, b): continue
                z.update(pairs=1, both=v[0], only=v[1], bad=v[2])
            P = [l.rstrip('\n').split('\t') for l in open(W + '/kpath_joint.tsv')]
            k = [f for f in P if f[0] == '2']
            if k: lr.append(float(k[0][1])); pv.append(float(k[0][3]))
            K = 1
            for f in P:
                if float(f[3]) > .01: break
                K = int(f[0]) + 1
            k3 += K >= 3
            kn = 1
            NP = W + '/kpath_joint_nopair.tsv'
            if os.path.exists(NP):
                for l in open(NP):
                    f = l.split('\t')
                    if float(f[3]) > .01: break
                    kn = int(f[0]) + 1
                np3 = z.update(np=1, np3=kn >= 3)
            trs = [T.truth(W, 5), T.truth(W, 1)]; sh = {T.shape(t) for t in trs}
            for m, ar in enumerate(arms): ok[m] += T.shape(T.tree(W, ar)) in sh
        d = [r for q in range(5) for r in ()]; rows.append((not trunk, ccf[a] - ccf[b], rel, [ccf[x] for x in c], batch, s, ccf[a], ccf[b], z, lr, pv, k3, ok))
print('gap batch tree older younger n_old n_young pairs 11 10 01 LR2->3(5 runs) p K3 right:lastweek,joint,joint+ordering')
for nt, g, rel, cc, B, s, ca, cb, z, lr, pv, k3, ok in sorted(rows, key=lambda r: r[:2]):
    m = lambda k: f'{z[k]/5:.1f}'
    print('TRUNK ' if not nt else 'below ', f'{g:.3f}', B, s, rel, cc, 'P(10)', f'{1 - cb / ca:.2f}', 'n',  m('na'), m('nb'), m('pairs'), m('both'), m('only'), m('bad'), [round(x, 1) for x in lr], 'K>=3 joint', k3, 'HP only', f"{z['np3']}/{z['np']}", 'right', ok)
