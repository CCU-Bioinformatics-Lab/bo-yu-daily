"""M7 (stacking): restart/ours.py with --init-clusters FILE (e.g. M4 pairassign output): skip K selection, take K and
labels from the file, run the soft tree search; --keep-labels keeps the file labels in the output (else the soft model relabels).
Based on: Own inference for 1+1, purity-1 long-read bulk: HP-specific binomial mixture clustering + exhaustive tree search
with sum-rule-constrained CCF fit and read-pair (same-haplotype co-occurrence) likelihood.
usage: ours.py IN_DIR OUT_DIR [--crit bic|icl] [--clusters-only]
Writes OUT_DIR/x_map.tsv, x_map.nwk (scorer format) and clusters.tsv (haploclone -c format)."""
import sys, os, csv, itertools, argparse
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln

ap = argparse.ArgumentParser()
ap.add_argument('inp'); ap.add_argument('out')
ap.add_argument('--crit', default='bic'); ap.add_argument('--kmax', type=int, default=6)
ap.add_argument('--pair-eps', type=float, default=0.01); ap.add_argument('--pair-w', type=float, default=1.0)
ap.add_argument('--min-size', type=int, default=1)
ap.add_argument('--tie', default='linear'); ap.add_argument('--assign', default='post'); ap.add_argument('--ksel', default='mix'); ap.add_argument('--soft', action='store_true'); ap.add_argument('--pi-iters', type=int, default=0); ap.add_argument('--pen', type=float, default=1.0); ap.add_argument('--out-prior', type=float, default=1.0); ap.add_argument('--reassign-iters', type=int, default=0)
ap.add_argument('--reassign', action='store_true', help='reassign SNVs with pairs after tree')
ap.add_argument('--init-clusters'); ap.add_argument('--keep-labels', action='store_true')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
rows = tsv(f'{a.inp}/data_hp.tsv')
ids = [r['mutation_id'] for r in rows]; N = len(ids); idx = {m: i for i, m in enumerate(ids)}
G = np.linspace(0.0025, 0.9975, 400)  # CCF grid
lg, l1g = np.log(G), np.log1p(-G)
# per-SNV log-likelihood on grid. Each haplotype has one copy, purity 1 -> alt fraction on SNV's HP = CCF.
LL = np.zeros((N, len(G)))
for i, r in enumerate(rows):
    a1, r1, a2, r2 = (int(r[k]) for k in ('alt_hp1', 'ref_hp1', 'alt_hp2', 'ref_hp2'))
    au, ru = int(r['alt_unphased']), int(r['ref_unphased'])
    base = au * np.log(G / 2) + ru * np.log1p(-G / 2)
    if r['snv_hp'] == 'HP1': LL[i] = a1 * lg + r1 * l1g + base
    elif r['snv_hp'] == 'HP2': LL[i] = a2 * lg + r2 * l1g + base
    else: LL[i] = np.logaddexp(r1 * l1g, r2 * l1g) - np.log(2) + base

def em(K, init, iters=200):
    c = np.array(init, float); pi = np.ones(K) / K
    gi = [np.abs(G - x).argmin() for x in c]
    prev = -np.inf
    for _ in range(iters):
        lp = LL[:, gi] + np.log(pi)
        mx = lp.max(1, keepdims=True); ll = (mx[:, 0] + np.log(np.exp(lp - mx).sum(1))).sum()
        w = np.exp(lp - mx); w /= w.sum(1, keepdims=True)
        pi = np.clip(w.sum(0) / N, 1e-6, None); pi /= pi.sum()
        gi = [int((w[:, k] @ LL).argmax()) for k in range(K)]
        if ll - prev < 1e-6: break
        prev = ll
    return ll, gi, pi, w

def fit(K):
    est = G[LL.argmax(1)]
    inits = [np.quantile(est, (np.arange(K) + 0.5) / K)]
    rng = np.random.default_rng(K)
    for _ in range(8): inits.append(np.sort(rng.choice(est, K, replace=False)))
    inits.append(np.linspace(0.05, 0.95, K))
    best = max((em(K, x) for x in inits), key=lambda t: t[0])
    return best

res = {}
for K in range(1, a.kmax + 1):
    ll, gi, pi, w = fit(K)
    ent = -(w * np.log(np.clip(w, 1e-300, None))).sum()
    p = 2 * K - 1
    bic = -2 * ll + p * np.log(N)
    res[K] = dict(ll=ll, gi=gi, pi=pi, w=w, bic=bic, icl=bic + 2 * ent)
    # stop if a cluster is (near) empty or duplicated
with open(f'{a.out}/kinfo.txt', 'w') as f:
    for k, v in res.items(): f.write(f"K{k} ll {v['ll']:.1f} bic {v['bic']:.1f} icl {v['icl']:.1f} ccf {[round(G[g],3) for g in v['gi']]}\n")

# ---- tree search
pairs = tsv(f'{a.inp}/pairs.tsv')
PH = np.array([r['snv_hp'] != 'NA' for r in rows])
ALT = np.array([int(r['alt_hp1']) + int(r['alt_hp2']) for r in rows]); REF = np.array([int(r['ref_hp1']) if r['snv_hp'] == 'HP1' else int(r['ref_hp2']) for r in rows])
R1 = np.array([int(r['ref_hp1']) for r in rows]); R2 = np.array([int(r['ref_hp2']) for r in rows])
def clusterLL(lab, K):
    out = []
    for k in range(K):
        m = lab == k; A = ALT[m & PH].sum(); Rf = REF[m & PH].sum(); na = np.where(m & ~PH)[0]
        r1, r2 = R1[na], R2[na]
        out.append((A, Rf, r1, r2))
    return out
def cll(st, c):
    A, Rf, r1, r2 = st
    v = A * np.log(c) + Rf * np.log1p(-c)
    if len(r1): v += (np.logaddexp(r1 * np.log1p(-c), r2 * np.log1p(-c)) - np.log(2)).sum()
    return v
def interp(f, c):
    return np.interp(c, G, f)
def tree_score(par, CL, lab, K, c0=None):
    root_k = par.index(-1)
    # par[k] = parent index or -1 ; constrained max of sum CL_k(c_k) + pair term over c
    kids = {k: [j for j in range(K) if par[j] == k] for k in range(K)}
    roots = [k for k in range(K) if par[k] == -1]
    cons = []
    for k in range(K):
        if kids[k]: cons.append({'type': 'ineq', 'fun': (lambda c, k=k: c[k] - sum(c[j] for j in kids[k]))})
    cons.append({'type': 'ineq', 'fun': lambda c: 1.0 - sum(c[j] for j in roots)})
    anc = {}
    for k in range(K):
        s = set(); x = par[k]
        while x != -1: s.add(x); x = par[x]
        anc[k] = s
    PI = np.array([lab[idx[p['mutation_i']]] for p in pairs], int); PJ = np.array([lab[idx[p['mutation_j']]] for p in pairs], int)
    PN = np.array([[int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')] for p in pairs], float).reshape(-1, 4)
    rel = np.array([0 if i == j else 1 if i in anc[j] else 2 if j in anc[i] else 3 for i, j in zip(PI, PJ)], int)
    eps = a.pair_eps
    def pairll(c):
        if len(PN) == 0: return 0.0
        ci, cj = c[PI], c[PJ]; z = np.zeros_like(ci)
        pr = np.where((rel == 0)[:, None], np.stack([ci, z, z, 1 - ci], 1),
             np.where((rel == 1)[:, None], np.stack([cj, ci - cj, z, 1 - ci], 1),
             np.where((rel == 2)[:, None], np.stack([ci, z, cj - ci, 1 - cj], 1), np.stack([z, ci, cj, 1 - ci - cj], 1))))
        pr = (1 - eps) * np.clip(pr, 0, 1) + eps / 4
        return float((PN * np.log(pr)).sum())
    def obj(c):
        c = np.clip(c, 1e-4, 1 - 1e-6)
        return -(sum(cll(CL[k], c[k]) for k in range(K)) + a.pair_w * pairll(c))
    x0 = np.array([min(max((CL[k][0] + 0.5) / (CL[k][0] + CL[k][1] + 1.0), 1e-3), 0.999) for k in range(K)])
    best = None
    starts = [x0]
    # feasible start: scale
    x1 = x0.copy()
    for _ in range(K):
        for k in range(K):
            if kids[k]: s = sum(x1[j] for j in kids[k]);  x1[kids[k]] *= min(1, x1[k] / s) if s > 0 else 1
    starts.append(x1 * 0.999)
    rng = np.random.default_rng(0)
    for _ in range(3): starts.append(np.clip(x1 * rng.uniform(0.7, 1.0, K), 1e-3, 0.999))
    for s in starts:
        o = minimize(obj, s, method='SLSQP', bounds=[(1e-4, 1 - 1e-6)] * K, constraints=cons)
        if all(cc['fun'](o.x) > -1e-6 for cc in cons) and (best is None or o.fun < best.fun): best = o
    if best is None: return -np.inf, None
    if os.environ.get('DBG2'):
        c=np.clip(best.x,1e-4,1-1e-6); ci,cj=c[PI],c[PJ]
        for q in range(len(PN)):
            if PI[q]!=PJ[q] or PI[q]!=root_k: print('PAIR',par,PI[q],PJ[q],rel[q],PN[q],round(float((PN[q]*pairprob(ci[q],cj[q],rel[q])).sum()),2),file=sys.stderr)
    return -best.fun, best.x

def trees(K):
    for par in itertools.product(range(-1, K), repeat=K):
        if sum(1 for p in par if p == -1) != 1: continue
        if any(par[k] == k for k in range(K)): continue
        ok = True
        for k in range(K):
            seen = set(); x = k
            while x != -1:
                if x in seen: ok = False; break
                seen.add(x); x = par[x]
            if not ok: break
        if ok: yield par

def labels(K):
    r = res[K]; w = r['w']
    if a.assign == 'equal':
        lab = LL[:, r['gi']].argmax(1)
    else: lab = w.argmax(1)
    used = sorted(set(lab)); return np.array([used.index(x) for x in lab]), len(used)
def ndepth(par):
    d = 0
    for k in range(len(par)):
        x = par[k]; dd = 0
        while x != -1: dd += 1; x = par[x]
        d = max(d, dd)
    return d
PAIRS_I = np.array([idx[p['mutation_i']] for p in pairs], int); PAIRS_J = np.array([idx[p['mutation_j']] for p in pairs], int)
PAIRS_N = np.array([[int(p[x]) for x in ('n11', 'n10', 'n01', 'n00')] for p in pairs], float).reshape(-1, 4)
def snvll(c):  # N x K read log-lik
    c = np.clip(c, 1e-4, 1 - 1e-6); lc, l1 = np.log(c)[None], np.log1p(-c)[None]
    v = ALT[:, None] * lc + REF[:, None] * l1
    na = np.logaddexp(R1[:, None] * l1, R2[:, None] * l1) - np.log(2)
    return np.where(PH[:, None], v, na)
def pairprob(ci, cj, rel):
    z = 0.0
    if rel == 0: pr = [ci, z, z, 1 - ci]
    elif rel == 1: pr = [cj, ci - cj, z, 1 - ci]
    elif rel == 2: pr = [ci, z, cj - ci, 1 - cj]
    else: pr = [z, ci, cj, 1 - ci - cj]
    return np.log((1 - a.pair_eps) * np.clip(pr, 0, 1) + a.pair_eps / 4)
def refine(par, lab, K):
    anc = {}
    for k in range(K):
        s_ = set(); x = par[k]
        while x != -1: s_.add(x); x = par[x]
        anc[k] = s_
    relf = lambda i, j: 0 if i == j else 1 if i in anc[j] else 2 if j in anc[i] else 3
    lab = lab.copy()
    s, c = tree_score(par, clusterLL(lab, K), lab, K)
    for it in range(a.reassign_iters):
        if c is None: break
        pi = np.bincount(lab, minlength=K) / N
        S = snvll(c) + (np.log(np.clip(pi, 1e-6, None)) if a.assign == 'post' else 0)
        new = S.argmax(1)
        inpair = sorted(set(PAIRS_I.tolist()) | set(PAIRS_J.tolist()))
        for sweep in range(3):
            for m in inpair:
                v = S[m].copy()
                for q in np.where((PAIRS_I == m) | (PAIRS_J == m))[0]:
                    i, j, n = PAIRS_I[q], PAIRS_J[q], PAIRS_N[q]
                    for k in range(K):
                        if i == m: v[k] += a.pair_w * (n * pairprob(c[k], c[new[j]], relf(k, new[j]))).sum()
                        else: v[k] += a.pair_w * (n * pairprob(c[new[i]], c[k], relf(new[i], k))).sum()
                new[m] = v.argmax()
        if os.environ.get('DBG'): print(par, it, round(s,2), int((new!=lab).sum()), np.bincount(new,minlength=K), file=sys.stderr)
        if (new == lab).all() or len(set(new)) < K: break
        lab = new
        s, c = tree_score(par, clusterLL(lab, K), lab, K)
    return s, c, lab
def soft_tree(par, K, pi, c0):
    anc = {}
    for k in range(K):
        s_ = set(); x = par[k]
        while x != -1: s_.add(x); x = par[x]
        anc[k] = s_
    REL = np.array([[0 if k == l else 1 if k in anc[l] else 2 if l in anc[k] else 3 for l in range(K)] for k in range(K)])
    kids = {k: [j for j in range(K) if par[j] == k] for k in range(K)}
    roots = [k for k in range(K) if par[k] == -1]
    cons = [{'type': 'ineq', 'fun': (lambda c, k=k: c[k] - sum(c[j] for j in kids[k]))} for k in range(K) if kids[k]]
    cons.append({'type': 'ineq', 'fun': lambda c: 1.0 - sum(c[j] for j in roots)})
    pi = np.array(pi, float); lpi = np.log(np.clip(pi, 1e-8, None))
    paired = np.zeros(N, bool); paired[PAIRS_I] = True; paired[PAIRS_J] = True
    first = {}
    for q in range(len(PAIRS_N)):
        for m in (PAIRS_I[q], PAIRS_J[q]): first.setdefault(m, q)
    useI = np.array([first[PAIRS_I[q]] == q for q in range(len(PAIRS_N))]); useJ = np.array([first[PAIRS_J[q]] == q and PAIRS_J[q] != PAIRS_I[q] for q in range(len(PAIRS_N))])
    eps = a.pair_eps
    def parts(c):
        c = np.clip(c, 1e-4, 1 - 1e-6)
        S = snvll(c) + lpi  # N x K
        un = S[~paired]; mx = un.max(1, keepdims=True); tot = (mx[:, 0] + np.log(np.exp(un - mx).sum(1))).sum()
        if len(PAIRS_N) == 0: return tot, None
        ck, cl = c[:, None] * np.ones((1, K)), c[None, :] * np.ones((K, 1))
        z = np.zeros((K, K))
        P = np.stack([np.select([REL == 0, REL == 1, REL == 2], [ck, cl, ck], z),
                      np.select([REL == 0, REL == 1, REL == 2], [z, ck - cl, z], ck),
                      np.select([REL == 0, REL == 1, REL == 2], [z, z, cl - ck], cl),
                      np.select([REL == 0, REL == 1, REL == 2], [1 - ck, 1 - ck, 1 - cl], 1 - ck - cl)], -1)
        lP = np.log((1 - eps) * np.clip(P, 0, 1) + eps / 4)  # K x K x 4
        pl = a.pair_w * np.einsum('qf,klf->qkl', PAIRS_N, lP)
        ri = np.where(useI[:, None], S[PAIRS_I], lpi[None]); rj = np.where(useJ[:, None], S[PAIRS_J], lpi[None])
        J = pl + ri[:, :, None] + rj[:, None, :]
        mx = J.reshape(len(J), -1).max(1)
        tot += (mx + np.log(np.exp(J - mx[:, None, None]).reshape(len(J), -1).sum(1))).sum()
        return tot, J
    x_prev = None
    for emit in range(a.pi_iters + 1):
        obj = lambda c: -parts(c)[0]
        x1 = np.array(c0 if x_prev is None else x_prev, float)
        for _ in range(K):
            for k in range(K):
                if kids[k]:
                    s_ = sum(x1[j] for j in kids[k])
                    if s_ > x1[k]: x1[kids[k]] *= x1[k] / s_
        rs = sum(x1[j] for j in roots)
        if rs > 1: x1[roots] /= rs
        best = None
        rng = np.random.default_rng(0)
        for st in [np.clip(x1 * 0.999, 1e-3, 0.9999)] + [np.clip(x1 * rng.uniform(0.8, 1.0, K), 1e-3, 0.9999) for _ in range(2)]:
            o = minimize(obj, st, method='SLSQP', bounds=[(1e-4, 1 - 1e-6)] * K, constraints=cons)
            if all(cc['fun'](o.x) > -1e-6 for cc in cons) and (best is None or o.fun < best.fun): best = o
        if best is None: return -np.inf, None, None

        if best is None: break
        x_prev = np.clip(best.x, 1e-4, 1 - 1e-6)
        if emit == a.pi_iters: break
        # update pi from responsibilities
        cc = x_prev; S = snvll(cc) + lpi; S = S - S.max(1, keepdims=True); W = np.exp(S); W /= W.sum(1, keepdims=True)
        _, J = parts(cc)
        if J is not None:
            Q = np.exp(J - J.reshape(len(J), -1).max(1)[:, None, None]); Q /= Q.sum((1, 2), keepdims=True)
            for q in range(len(J)):
                W[PAIRS_I[q]] = Q[q].sum(1); W[PAIRS_J[q]] = Q[q].sum(0)
        pi = np.clip(W.mean(0), 1e-6, None); pi /= pi.sum(); lpi = np.log(pi)
    c = np.clip(best.x, 1e-4, 1 - 1e-6)
    lab = (snvll(c) + a.out_prior * lpi).argmax(1)
    _, J = parts(c)
    if J is not None:
        for q in range(len(J)):
            k, l = np.unravel_index(J[q].argmax(), (K, K))
            lab[PAIRS_I[q]] = k; lab[PAIRS_J[q]] = l
    return -best.fun, c, lab
def best_tree(lab0, K):
    sc = []
    if a.soft:
        pi = np.bincount(lab0, minlength=K) / N
        c0 = [min(max((clusterLL(lab0, K)[k][0] + .5) / (clusterLL(lab0, K)[k][0] + clusterLL(lab0, K)[k][1] + 1.), 1e-3), .999) for k in range(K)]
    for par in trees(K):
        if a.soft: s, c, lab = soft_tree(par, K, pi, c0)
        else: s, c, lab = refine(par, lab0, K)
        sc.append((s, par, c, lab))
    sc.sort(key=lambda t: -t[0]); top = sc[0]
    near = [t for t in sc if top[0] - t[0] < 1e-3]
    if len(near) > 1:
        near.sort(key=lambda t: -ndepth(t[1]) if a.tie == 'linear' else ndepth(t[1])); top = near[0]
    return top, sc
cand = {}
if a.init_clusters:
    fl = {r['mutation_id']: r['cluster_id'] for r in tsv(a.init_clusters)}
    names = sorted(set(fl.values())); lab0 = np.array([names.index(fl[m]) for m in ids]); K = len(names)
    top, sc = best_tree(lab0, K)
    if a.keep_labels: top = (top[0], top[1], top[2], lab0)
    cand[K] = (-2 * top[0], top[3], K, top, sc)
kb = min(res, key=lambda k: res[k][a.crit])
if a.init_clusters: kb = -1
klist = [] if a.init_clusters else [kb] if a.ksel == 'mix' else [k for k in range(1, a.kmax + 1) if k <= kb + 1]
for K0 in klist:
    lab, K = labels(K0)
    top, sc = best_tree(lab, K)
    pen = a.pen * (2 * K - 1) * np.log(N)
    cand[K0] = (-2 * top[0] + pen, top[3], K, top, sc)
with open(f'{a.out}/kinfo.txt', 'a') as f:
    for k, v in cand.items(): f.write(f'joint K{k} crit {v[0]:.1f} tree {v[3][1]}\n')
crit, lab, K, top, sc = min(cand.values(), key=lambda v: v[0])
with open(f'{a.out}/clusters.tsv', 'w') as f:
    f.write('mutation_id\tsample_id\tcluster_id\n')
    for m, l in zip(ids, lab): f.write(f'{m}\tS1\t{l}\n')
s, par, c, lab = top
with open(f'{a.out}/trees.txt', 'w') as f:
    for t in sc[:10]: f.write(f'{t[0]:.3f} {t[1]} {np.round(t[2],3) if t[2] is not None else None}\n')
def nwk(k):
    ch = [j for j in range(K) if par[j] == k]
    return (f"({','.join(nwk(j) for j in ch)}){k}" if ch else f"{k}")
root = par.index(-1)
open(f'{a.out}/x_map.nwk', 'w').write(f'({nwk(root)})root;\n')
with open(f'{a.out}/x_map.tsv', 'w') as f:
    f.write('mutation_id\tclone_id\tcluster_id\tsample_id\tccf\tclonal_prev\n')
    for m, l in zip(ids, lab): f.write(f'{m}\t{l}\t{l}\tS1\t{c[l]:.4f}\t0\n')
