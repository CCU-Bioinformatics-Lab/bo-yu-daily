"""IDP2 = idp.py with ONE change: VAF term per-read error E_VAF = 0.01 (rule in RULE.md); data idp2 (HP mis-tag + pair error).
usage: OMP_NUM_THREADS=1 python3 idp2.py [B] [settings...] > /bip8_disk/boyu114/autoexp_20261213b_data/idp2/idp2.jsonl
       python3 idp2.py --test  (small self-checks)"""
import csv, json, sys, itertools, numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp as _lse


def logsumexp(x, axis=None):
    m = np.max(x, axis=axis, keepdims=True); m = np.where(np.isfinite(m), m, 0.0)
    r = np.log(np.sum(np.exp(x - m), axis=axis, keepdims=True)) + m
    return np.squeeze(r, axis=axis) if axis is not None else float(r.ravel()[0])

H = '/bip8_disk/boyu114/autoexp_20261213b_data/idp2'
EPS = {'L36': 0.026, 'L111': 0.026}
E = 1e-3
E_VAF = 0.01
pr = lambda c: clip(np.asarray(c, float)) * (1 - E_VAF) + (1 - clip(np.asarray(c, float))) * E_VAF
BRUTE_MAX = 20000
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
clip = lambda c: np.clip(c, 1e-4, 1 - 1e-4)


def anc_from_parent(par):
    """M[A,B] = A is ancestor of B or A == B (par[k] = -1 for a root)."""
    K = len(par); M = np.eye(K, dtype=bool)
    for k in range(K):
        x = par[k]
        while x != -1: M[x, k] = True; x = par[x]
    return M


def forests(n):
    """All rooted forests on n labelled nodes as parent vectors (-1 = root)."""
    for pv in itertools.product(range(-1, n), repeat=n):
        if any(pv[k] == k for k in range(n)): continue
        ok = True
        for k in range(n):
            x, seen = k, 0
            while x != -1 and seen <= n: x = pv[x]; seen += 1
            if x != -1: ok = False; break
        if ok: yield list(pv)


def qtensor(c, M, eps):
    """(K,K,4) pattern probabilities 11,10,01,00 for labels (A,B)."""
    c = np.asarray(c, float); cA = c[:, None] * np.ones((1, len(c))); cB = cA.T
    p11 = np.where(M, cB, np.where(M.T, cA, 0.0))
    p = np.clip(np.stack([p11, cA - p11, cB - p11, 1 - cA - cB + p11], -1), 0, 1); p = p / p.sum(-1, keepdims=True)
    if eps > 0:
        s, f = 1 - eps, eps
        p = np.stack([p[..., 0] * s * s, p[..., 0] * s * f + p[..., 1] * s, p[..., 0] * s * f + p[..., 2] * s,
                      p[..., 0] * f * f + (p[..., 1] + p[..., 2]) * f + p[..., 3]], -1)
    p = p * (1 - 4 * E) + E
    return p / p.sum(-1, keepdims=True)


class Plan:
    """Pair-graph components grouped for exact label marginalisation with K labels."""
    def __init__(self, nsnv, pi, pj, K):
        self.K = K; par = list(range(nsnv))
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for s, t in zip(pi, pj): par[f(s)] = f(t)
        inpair = set(pi) | set(pj); comps = {}
        for v in sorted(inpair): comps.setdefault(f(v), []).append(v)
        self.single = np.array(sorted(set(range(nsnv)) - inpair), int)
        loc = {}; bysize = {}
        for r, nodes in comps.items():
            for q, v in enumerate(nodes): loc[v] = (r, q)
            bysize.setdefault(len(nodes), []).append(r)
        self.groups = []; self.big = []
        for sz, roots in sorted(bysize.items()):
            cid = {r: x for x, r in enumerate(roots)}
            edges = [(e, cid[loc[s][0]], loc[s][1], loc[t][1]) for e, (s, t) in enumerate(zip(pi, pj)) if loc[s][0] in cid]
            if K ** sz <= BRUTE_MAX:
                CF = np.array(list(itertools.product(range(K), repeat=sz)), int)
                N = np.array([comps[r] for r in roots], int)
                combos = {}
                for e, ci, la, lb in edges: combos.setdefault((la, lb), []).append((e, ci))
                cmb = [(CF[:, la] * K + CF[:, lb], np.array([x[0] for x in v]), np.array([x[1] for x in v]))
                       for (la, lb), v in combos.items()]
                self.groups.append((N, CF, cmb))
            else:
                for r in roots:
                    self.big.append((comps[r], [(e, loc[pi[e]][1], loc[pj[e]][1]) for e, c_, _, _ in edges if c_ == cid[r]]))

    def ll(self, U, Psi):
        """U (nsnv,K) unary log terms; Psi (npairs,K*K) pair log terms."""
        tot = logsumexp(U[self.single], axis=1).sum()
        for N, CF, cmb in self.groups:
            T = np.zeros((len(N), len(CF)))
            for n in range(N.shape[1]): T += U[N[:, n]][:, CF[:, n]]
            for idx, es, cs in cmb: T[cs] += Psi[es][:, idx]  # one edge per (la, lb) per component
            tot += logsumexp(T, axis=1).sum()
        K = self.K
        for nodes, edges in self.big:  # variable elimination in log space
            facs = [((q,), U[v]) for q, v in enumerate(nodes)] + [((la, lb), Psi[e].reshape(K, K)) for e, la, lb in edges]
            for v in range(len(nodes)):
                use = [f for f in facs if v in f[0]]; facs = [f for f in facs if v not in f[0]]
                sc = sorted(set(x for f in use for x in f[0]))
                J = np.zeros((K,) * len(sc))
                for vs, arr in use:
                    shape = [K if x in vs else 1 for x in sc]
                    perm = [vs.index(x) for x in sc if x in vs]
                    J = J + np.transpose(arr, perm).reshape(shape)
                ax = sc.index(v); facs.append((tuple(x for x in sc if x != v), logsumexp(J, axis=ax)))
            tot += sum(float(np.asarray(f[1])) for f in facs)
        return float(tot)


def unary(a, d, c, w):
    c = pr(c)
    return a[:, None] * np.log(c) + (d - a)[:, None] * np.log1p(-c) + np.log(w)


def full_ll(a, d, cnt, plan, c, w, M, eps):
    return plan.ll(unary(a, d, c, w), cnt @ np.log(qtensor(c, M, eps)).reshape(-1, 4).T)


def h0_fit(a, d, cnt, plan0, cr, wm, cands, lo, hi, eps):
    """Max over forests (ancestor matrices) and merged ccf (last label)."""
    best = None; g = np.linspace(lo, hi, 11); st = g[1] - g[0]
    for M in cands:
        f = lambda m: -full_ll(a, d, cnt, plan0, np.append(cr, m), wm, M, eps)
        vals = [f(x) for x in g]; k = int(np.argmin(vals)); x0, v0 = g[k], vals[k]
        r = minimize_scalar(f, bounds=(max(lo, x0 - st), min(hi, x0 + st)), method='bounded', options={'xatol': 1e-5})
        if r.fun < v0: x0, v0 = r.x, r.fun
        if best is None or -v0 > best[0]: best = (-v0, x0, M)
    return best


def one(job):
    S, s, B = job; eps = EPS[S]; W = f'{H}/{S}/s{s}/in'
    tt = tsv(f'{W}/truth_tree.tsv'); tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/truth.tsv')}
    rows = [r for r in tsv(f'{W}/data_hp.tsv') if r['snv_hp'] in ('HP1', 'HP2')]
    h = [r['snv_hp'].lower() for r in rows]
    a = np.array([int(r['alt_' + x]) for r, x in zip(rows, h)]); d = np.array([int(r['ref_' + x]) + int(r['alt_' + x]) for r, x in zip(rows, h)])
    idx = {r['mutation_id']: k for k, r in enumerate(rows)}
    cl = [r['clone'] for r in tt]; cc = np.array([float(r['true_ccf']) for r in tt]); K = len(cl)
    par = [-1 if r['parent'] == 'root' else cl.index(r['parent']) for r in tt]; Mt = anc_from_parent(par)
    lab = np.array([cl.index(tc[r['mutation_id']]) for r in rows])
    n = np.array([(lab == k).sum() for k in range(K)]); w = np.maximum(n, 1e-9) / n.sum()
    nsup = [int(((lab == k) & (a >= 2)).sum()) for k in range(K)]
    P = []
    for r in tsv(f'{W}/pairs.tsv'):
        x = [int(r[k]) for k in ('n11', 'n10', 'n01', 'n00')]
        if sum(x) and r['mutation_i'] in idx and r['mutation_j'] in idx: P.append([idx[r['mutation_i']], idx[r['mutation_j']]] + x)
    P = np.array(P, int).reshape(-1, 6); pi, pj, cnt = P[:, 0], P[:, 1], P[:, 2:].astype(float); ntot = P[:, 2:].sum(1)
    plan1 = Plan(len(a), list(pi), list(pj), K); plan0 = Plan(len(a), list(pi), list(pj), K - 1)
    forest_list = [anc_from_parent(f) for f in forests(K - 1)]
    rng = np.random.default_rng(s); ll1 = full_ll(a, d, cnt, plan1, cc, w, Mt, eps); out = []
    for i, j in itertools.combinations(range(K), 2):
        keep = [k for k in range(K) if k not in (i, j)]
        cr = cc[keep]; wm = np.append(w[keep], w[i] + w[j])
        sub = Mt[np.ix_(keep, keep)]; cands = [M for M in forest_list if (M[:K - 2, :K - 2] == sub).all()]
        lo, hi = max(1e-4, min(cc[i], cc[j]) - 0.1), min(1 - 1e-4, max(cc[i], cc[j]) + 0.1)
        ll0, cm, M0 = h0_fit(a, d, cnt, plan0, cr, wm, cands, lo, hi, eps); T = 2 * (ll1 - ll0)
        c0 = np.append(cr, cm); Q0 = qtensor(c0, M0, eps); ge = nb = 0
        for _ in range(B):
            z = rng.choice(K - 1, size=len(a), p=wm / wm.sum()); ab = rng.binomial(d, pr(c0[z]))
            cb = rng.multinomial(ntot, Q0[z[pi], z[pj]]).astype(float) if len(P) else cnt
            Tb = 2 * (full_ll(ab, d, cb, plan1, cc, w, Mt, eps) - h0_fit(ab, d, cb, plan0, cr, wm, cands, lo, hi, eps)[0])
            nb += 1; ge += Tb >= T
            if ge >= 24: break
        inij = np.isin(lab[pi], (i, j)) & np.isin(lab[pj], (i, j)); cross = (lab[pi] != lab[pj]) & inij
        one_in = np.isin(lab[pi], (i, j)) ^ np.isin(lab[pj], (i, j))
        out.append(dict(i=cl[i], j=cl[j], ci=cc[i], cj=cc[j], rel='anc' if Mt[i, j] or Mt[j, i] else 'unrel',
                        T=round(T, 2), p=(1 + ge) / (B + 1), nb=nb, cm=round(float(cm), 4), ncand=len(cands),
                        n_ij=int(cross.sum()), n_in=int(inij.sum()), n_one=int(one_in.sum())))
    bad = {cl[k] for k in range(K) if nsup[k] < 5} | {x for q in out if q['p'] >= 0.05 for x in (q['i'], q['j'])}
    return dict(setting=S, seed=s, K=K, eps=eps, clones=cl, ccf=cc.tolist(), n=n.tolist(), nsup=nsup, npairs=len(P),
                pairs=out, r1=[cl[k] for k in range(K) if nsup[k] < 5], unident=sorted(bad), ident=int(not bad))


def test():
    rng = np.random.default_rng(1)
    # exact marginal: brute force over all labels on a tiny problem equals Plan.ll (both brute and elimination paths)
    K = 3; ns = 7; U = rng.normal(size=(ns, K)); pi = [0, 1, 2, 2, 4]; pj = [1, 2, 3, 0, 5]; Psi = rng.normal(size=(5, K * K))
    ref = _lse([sum(U[v, z[v]] for v in range(ns)) + sum(Psi[e, z[pi[e]] * K + z[pj[e]]] for e in range(5))
                     for z in itertools.product(range(K), repeat=ns)])
    global BRUTE_MAX
    for bm in (20000, 1):
        BRUTE_MAX = bm; print('plan', bm, round(Plan(ns, pi, pj, K).ll(U, Psi) - ref, 10))
    BRUTE_MAX = 20000
    q = qtensor([1.0, 0.6, 0.3], anc_from_parent([-1, 0, 0]), 0.0)
    print('sib 1-2', q[1, 2].round(4), 'anc 0-1', q[0, 1].round(4), 'sum', q.sum(-1).round(6).ravel())
    print('forests(2,3,4)', [sum(1 for _ in forests(n)) for n in (2, 3, 4)])


if __name__ == '__main__':
    if sys.argv[1:] == ['--test']: test(); sys.exit()
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 499; Ss = sys.argv[2:] or ['L36', 'L111']
    jobs = [(S, s, B) for s in list(range(2081, 2121)) + list(range(2041, 2081)) + list(range(2001, 2041)) for S in Ss]
    with Pool(25) as Pl:
        for r in Pl.imap_unordered(one, jobs): print(json.dumps(r), flush=True)
