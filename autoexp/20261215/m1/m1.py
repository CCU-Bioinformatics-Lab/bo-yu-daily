"""M1 (autoexp 20261215 main line; mainstream method family) = A7 + a second, pair-driven K test.
A7 (autoexp/20261214/a7/sc7od.py, frozen, imported unchanged) tests K -> K+1 with LR = 2(F_{K+1} - F_K) where F_{K+1} is the
best of MANY candidates (VAF splits, all trees) and refers it to a bootstrap of the same full search. The bootstrap null of
that search absorbs VAF over-fitting freedom, so a split whose evidence is mostly in same-read pairs can stay below it.
M1 adds, whenever the A7 test does not reject, a pair-driven test: candidate K+1 fits = only the discordant-pair splits
(SNVs of cluster j on the 'absent' side of a within-j pair with one-way 10/01 reads -> new cluster, as child of j, or as
sibling when j is not the trunk), EM started from those labels; T_pair = 2(F_pair - F_K), referred to a bootstrap of the
SAME restricted procedure on replicates simulated from the K fit (consistent simulator of A7). Reject at ALPHA_PAIR.
If rejected, K+1 = that fit and the loop goes on (both tests again). Everything else as A7.
env: SC7_E, A7_RV, A7_ARM (default m1), M1_ALPHA (default 0.05).  usage: python3 m1.py <W> <eps>"""
import sys, os, csv, importlib.util
import numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/scratch')
import scratch_method as sm
_orig = sm.load


def load(W):  # same as autoexp/20261214/a7/sc7od_na.py (NA hp -> HP1)
    rows = list(csv.DictReader(open(f'{W}/in/data_hp.tsv'), delimiter='\t'))
    if all(r['snv_hp'] != 'NA' for r in rows): return _orig(W)
    ids = [r['mutation_id'] for r in rows]
    h = [r['snv_hp'][-1] if r['snv_hp'] != 'NA' else '1' for r in rows]
    a = np.array([int(r[f'alt_hp{x}']) for r, x in zip(rows, h)], float)
    n = a + np.array([int(r[f'ref_hp{x}']) for r, x in zip(rows, h)], float)
    idx = {m: i for i, m in enumerate(ids)}; pairs = []
    for r in csv.DictReader(open(f'{W}/in/pairs.tsv'), delimiter='\t'):
        i, j = idx.get(r['mutation_i']), idx.get(r['mutation_j'])
        if i is None or j is None: continue
        pairs.append((i, j, int(r['n11']), int(r['n10']), int(r['n01']), int(r['n00'])))
    return ids, a, n, pairs


sm.load = load
spec = importlib.util.spec_from_file_location('a7', '/bip8_disk/boyu114/main_work/autoexp/20261214/a7/sc7od.py')
A = importlib.util.module_from_spec(spec); spec.loader.exec_module(A)
ALPHA_PAIR = float(os.environ.get('M1_ALPHA', '0.05'))


def pair_cands(d, fit):
    K = len(fit.par); par = fit.par; z = fit.R.argmax(1); st = d.st; out = []
    for j in range(K):
        mj = np.where(z == j)[0]
        if len(mj) < 2: continue
        inj = (z[st.pi] == j) & (z[st.pj] == j); low = set()
        for e in np.where(inj)[0]:
            n11, n10, n01, _ = d.cnt[e]
            if n10 > 0 and n01 == 0: low.add(st.pj[e])
            elif n01 > 0 and n10 == 0: low.add(st.pi[e])
        if not low or len(low) >= len(mj): continue
        gz = z.copy(); gz[list(low)] = K
        out.append((list(par) + [j], dict(z0=gz)))
        if j != 0: out.append((list(par) + [par[j]], dict(z0=gz)))
    return out


def fit_pair(d, fit, eps):
    cands = pair_cands(d, fit)
    if not cands: return None
    best = None
    for p2, kw in cands:
        f = A.em(d, p2, eps, **kw)
        if best is None or f.F > best.F: best = f
    return best


def boot_pair(d, fK, fK1, eps, rng):
    T = 2 * (fK1.F - fK.F); ge = 0; nb = 0; lim = int(np.floor(ALPHA_PAIR * (A.B + 1))) - 1
    for _ in range(A.B):
        db = A.simulate(d, fK, eps, rng)
        bK = A.em(db, fK.par, eps, c=fK.c, w=fK.w)
        bK1 = fit_pair(db, bK, eps)
        nb += 1; ge += (2 * (bK1.F - bK.F) if bK1 is not None else 0.0) >= T - 1e-6
        if ge > lim: break
    return T, (1 + ge) / (nb + 1), ge <= lim, nb


def run(W, eps=0.0):
    ids, a, n, pairs = A.load(W)
    P = np.array(pairs, float).reshape(-1, 6)
    st = A.Struct(len(a), P[:, 0].astype(int), P[:, 1].astype(int))
    A.RV = float(os.environ['A7_RV'])
    d = A.Data(a, n, P[:, 2:], st); rng = np.random.default_rng(A.SEED); rng2 = np.random.default_rng(A.SEED + 1)
    fK = A.em(d, [-1], eps, c=[1.0], w=[1.0]); path = []
    while len(fK.par) < A.KMAX:
        fK1 = A.fit_next(d, fK, eps, rng)
        T, p, rej, nb = A.boot_p(d, fK, fK1, eps, rng)
        path.append(('a7', len(fK.par), round(T, 1), round(p, 3), nb))
        if rej:
            fK = fK1; continue
        fP = fit_pair(d, fK, eps)
        if fP is None: break
        T, p, rej, nb = boot_pair(d, fK, fP, eps, rng2)
        path.append(('pair', len(fK.par), round(T, 1), round(p, 3), nb))
        if not rej: break
        fK = fP
    K = len(fK.par); best = fK; eps_ = eps
    if 2 < K <= 5:
        z = fK.R.argmax(1); cands = []
        for par in A.trees(K):
            cands.append((par, dict(c=fK.c, w=fK.w))); cands.append((par, dict(z0=z)))
        fits = []
        short = sorted(((A.em(d, par, eps_, iters=A.NSCREEN, **kw).F, i) for i, (par, kw) in enumerate(cands)), key=lambda x: -x[0])
        for _, i in short[:3 * A.NKEEP]:
            par, kw = cands[i]; fits.append(A.em(d, par, eps_, **kw))
        fits.append(fK)
        top = max(f.F for f in fits)
        best = sorted([f for f in fits if f.F > top - A.TIE], key=lambda f: (A.chains(f.par), -f.F))[0]
    z = A.sizelab(best.R); par = list(best.par); c = best.c
    used = [k for k in range(K) if (z == k).any() or k == 0]
    def up(k):
        while k not in used: k = par[k]
        return k
    newpar = [-1 if k == 0 else used.index(up(par[k])) for k in used]
    z = np.array([used.index(x) for x in z]); c = c[used]; K = len(used)
    arm = os.environ.get('A7_ARM', 'm1')
    with open(f'{W}/{arm}_map.tsv', 'w') as f:
        f.write('mutation_id\tclone_id\tccf\n')
        for m, k in zip(ids, z): f.write(f'{m}\t{k}\t{c[k]:.4f}\n')
    def nw(k):
        kids = [x for x in range(K) if newpar[x] == k]
        return (f"({','.join(nw(x) for x in kids)}){k}" if kids else str(k))
    open(f'{W}/{arm}_map.nwk', 'w').write(f'({nw(0)})root;\n')
    return K, [round(x, 3) for x in c], newpar, path


if __name__ == '__main__':
    import time
    t = time.time(); eps = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    r = run(sys.argv[1], eps)
    print(sys.argv[1], *r, f'{time.time() - t:.1f}s', flush=True)
