"""Step 1: for trees 4 and 28, five read draws: pairs between parent and child, evidence for 3 against 2 clusters (2 x delta log-likelihood) and SNV labels.
search = the frozen program's own best 3-cluster fit; truth = EM started from the true labels; VAF = same with the pair table dropped.
at truth = likelihood at the true CCFs and true proportions, no fitting. usage: python3 evidence.py > evidence.txt"""
import collections, numpy as np
import lib
g = lib.model(); A, em, EA = g['A'], g['em'], g['EA']
def F_at(d, c, w, par):
    K = len(par); M = A.anc(par); P = g['logsumexp'](g['psi'](d, np.asarray(c, float), M, EA), 0) if len(d.cnt) else np.zeros((0, K * K)); return d.st.estep(A.unary(d, np.asarray(c, float), np.asarray(w, float)), P, K)[0]
for s, p, c in ((4, '5', '3'), (28, '5', '1')):
    cc = {r['clone']: float(r['true_ccf']) for r in lib.tsv(f'{lib.OLD}/q0/s{s}/in/truth_tree.tsv')}; print(f'== tree {s}: parent {cc[p]} child {cc[c]}')
    for q in range(5):
        W = f'{lib.OLD}/q{q}/s{s}'; ids, a, n, pairs = A.load(W); seen = {r['mutation_id'] for r in lib.tsv(W + '/work/a1.tsv')}; assert set(ids) == seen, (len(ids), len(seen))
        pairs = [x for x in pairs if sum(x[2:]) > 0]; tc = {r['mutation_id']: r['clone'] for r in lib.tsv(W + '/in/truth.tsv')}; z = np.array([{'4': 0, p: 1, c: 2}[tc[m]] for m in ids]); r = {}
        for tag, P in (('all', pairs), ('VAF', [(0, 1, 0, 0, 0, 0)])):
            Q = np.array(P, float).reshape(-1, 6); st = A.Struct(len(a), Q[:, 0].astype(int), Q[:, 1].astype(int)); d = A.Data(a, n, Q[:, 2:], st); rng = np.random.default_rng(A.SEED)
            f1 = em(d, [-1], EA, c=[1.0], w=[1.0]); f2 = A.fit_next(d, f1, EA, rng); f3 = A.fit_next(d, f2, EA, rng); t = em(d, [-1, 0, 1], EA, z0=z)
            w = np.bincount(z, minlength=3) / len(z); r[tag] = (2 * (f3.F - f2.F), 2 * (t.F - f2.F), 2 * (F_at(d, [1, cc[p], cc[c]], w, [-1, 0, 1]) - f2.F)); r[tag + 'c'] = t.c, t.w
        v = a / n; X = lib.cross(W, p, c); K = lib.K_of(W + '/kpath_joint.tsv'); lab = {x['mutation_id']: int(x['cluster_id']) for x in lib.tsv(W + '/joint_c.tsv')}; conf = collections.Counter((int(k), lab[m]) for m, k in zip(ids, z))
        print(f'draw {q}: K {K} | pairs {[(i, j, x) for i, j, x in X]} | 2dLL all: search {r["all"][0]:.1f} truth-start {r["all"][1]:.1f} at-truth {r["all"][2]:.1f} | VAF only: search {r["VAF"][0]:.1f} truth-start {r["VAF"][1]:.1f} at-truth {r["VAF"][2]:.1f}'
              f' | own-HP VAF mean parent {v[z==1].mean():.3f} child {v[z==2].mean():.3f} sd {v[z>0].std():.3f} depth {n[z>0].mean():.1f} | truth 1=parent 2=child -> label', {k: conf[k] for k in sorted(conf) if k[0]})
