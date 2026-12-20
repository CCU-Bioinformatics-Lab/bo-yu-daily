"""Joint clustering (joint_clean.py, unchanged likelihood and 1% test) + hard no-noise rule, see README.md. usage: python3 joint_rule.py <W>
-> W/kpath_rule.tsv, W/rule_c.tsv (haploclone -c), W/rule_info.txt (K of the test alone, Kmin, K, forced steps, pairs breaking the rule before / after)"""
import sys, os
H = os.path.dirname(os.path.abspath(__file__)); s = open(H + '/../2026-12-19_joint_same_reads/joint_clean.py').read(); W = sys.argv[1]
a_ = "exec(compile(s, 'm6c_clean', 'exec'))"; assert a_ in s
exec(compile(s.replace(a_, "exec(compile(s.split(\"if __name__ == '__main__':\")[0], 'm6c_clean', 'exec'))"), 'jc', 'exec'))
BIG = 1e3; _psi, _un = psi, A.unary
def psi(d, c, M, eps):
    P = _psi(d, c, M, eps); h = getattr(d, 'hard', None)
    if h is not None: K = len(c); P = P.copy(); P[np.ix_(range(4), np.where(h[0])[0], [k * K + k for k in range(K)])] -= BIG
    return P
def unary(d, c, w):
    U = _un(d, c, w); h = getattr(d, 'hard', None)
    if h is not None: U = U.copy(); U[h[1], 0] -= BIG
    return U
A.unary = unary
def kmin(ref, E):
    """fewest clusters: trunk (only SNVs without a ref read) + k others, no edge inside a cluster"""
    adj = {}
    for i, j in E: adj.setdefault(i, set()).add(j); adj.setdefault(j, set()).add(i)
    comp, seen = [], set()
    for v in adj:
        if v in seen: continue
        q = [v]; seen.add(v)
        for x in q:
            for y in adj[x] - seen: seen.add(y); q.append(y)
        comp.append(q)
    def ok(q, k, col):
        if len(col) == len(q): return True
        v = q[len(col)]; used = {col[x] for x in adj[v] if x in col}
        return any(ok(q, k, {**col, v: c}) for c in range(1 if ref[v] else 0, min(k, max(col.values(), default=0) + 1) + 1) if c not in used)
    k = int(ref.any())
    while not all(ok(q, k, {}) for q in comp): k += 1
    return 1 + k
eps = EA; BB = 99; ids, a, n, pairs = A.load(W); pairs = [p for p in pairs if sum(p[2:]) > 0]
P = np.array(pairs, float).reshape(-1, 6); pi, pj = P[:, 0].astype(int), P[:, 1].astype(int); dis = P[:, 3] + P[:, 4] > 0; ref = n - a > 0
st = A.Struct(len(a), pi, pj); d = A.Data(a, n, P[:, 2:], st); dh = A.Data(a, n, P[:, 2:], st); dh.hard = (dis, ref)
KM = kmin(ref, list(zip(pi[dis], pj[dis]))); rng = np.random.default_rng(A.SEED); out = []; forced = []; KT = None
viol = lambda z: (int((z[pi[dis]] == z[pj[dis]]).sum()), int((z[ref] == 0).sum()))
f = em(d, [-1], eps, c=[1.0], w=[1.0])
while len(f.par) < 7:
    g = A.fit_next(d, f, eps, rng); T = max(0.0, 2 * (g.F - f.F)); nul = []; K = len(f.par)
    if T > 250: pg = 0.0
    else:
        for _ in range(BB):
            db = simulate(d, f, eps, rng); b0 = em(db, f.par, eps, c=f.c, w=f.w); nul.append(max(0.0, 2 * (A.fit_next(db, b0, eps, rng).F - b0.F)))
            if sum(x >= T for x in nul) >= 12: break
        nul = np.array(nul); pos = nul[nul > .05]; p = (1 + (nul >= T).sum()) / (len(nul) + 1)
        if T <= .05 or len(pos) < 5 or len(nul) < BB: pg = p
        else: k = pos.mean() ** 2 / pos.var(); pg = len(pos) / len(nul) * stats.gamma.sf(T, k, scale=pos.var() / pos.mean())
    if pg > .01:
        KT = KT or K
        if K >= KM: out.append((K, round(T, 2), f'{pg:.2e}', 'stop')); break
        h0 = em(dh, f.par, eps, c=f.c, w=f.w); g = A.fit_next(dh, h0, eps, rng); forced.append(K)
        out.append((K, round(T, 2), f'{pg:.2e}', 'forced'))
    else: out.append((K, round(T, 2), f'{pg:.2e}', 'test'))
    f = g
KT = KT or len(f.par); z0 = f.R.argmax(1); fh = em(dh, f.par, eps, c=f.c, w=f.w); z = fh.R.argmax(1)
open(W + '/rule_c.tsv', 'w').write('mutation_id\tsample_id\tcluster_id\n' + ''.join(f'{m}\tS1\t{k}\n' for m, k in zip(ids, z)))
open(W + '/rule_info.txt', 'w').write('\t'.join(map(str, (KT, KM, len(f.par), len(set(z)), forced, *viol(z0), *viol(z), ','.join(map(str, fh.par)), ','.join(f'{x:.3f}:{(z == i).sum()}' for i, x in enumerate(fh.c))))) + '\n')
open(W + '/kpath_rule.tsv', 'w').write(''.join('\t'.join(map(str, o)) + '\n' for o in out))
