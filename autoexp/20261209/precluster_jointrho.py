"""HP pre-clustering with the number of clusters K and the overdispersion rho estimated together
(autoexp 20261209, attempt 1). Each K: zero-truncated beta-binomial mixture with one shared rho,
rho profiled over a grid; rates on a fine grid so the M step is a matrix product. K by a forward
parametric-bootstrap LRT whose null data come from the fitted K model *with its rho*, and both K and
K+1 re-profile rho on every replicate.
Only phased SNVs with one haplotype copy are fitted (1+1 data); others are assigned afterwards.
Usage: python3 precluster_jointrho.py data_hp.tsv out_clusters.tsv [--B 40] [--alpha 0.05] [--seed 0]
Prints one line: K, rho, rates."""
import argparse, csv, sys
import numpy as np
from scipy.special import betaln, gammaln

RHOS = np.array([0, 0.0005, 0.001, 0.002, 0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05])
P = np.concatenate([np.linspace(0.0025, 0.9975, 399), [0.999]])

def logpmf(a, d, rho):
    """N x G log zero-truncated beta-binomial (binomial when rho = 0)."""
    a = a[:, None]; d = d[:, None]; p = P[None, :]
    lc = gammaln(d + 1) - gammaln(a + 1) - gammaln(d - a + 1)
    if rho == 0:
        l = lc + a * np.log(p) + (d - a) * np.log1p(-p)
        l0 = d * np.log1p(-p)
    else:
        al = p * (1 - rho) / rho; be = (1 - p) * (1 - rho) / rho
        l = lc + betaln(a + al, d - a + be) - betaln(al, be)
        l0 = betaln(al, d + be) - betaln(al, be)
    return l - np.log(-np.expm1(l0))

def em(L, k, starts, iters=100):
    best = None
    for s in starts:
        g = np.array(sorted(np.searchsorted(P, np.clip(s, P[0], P[-1]))))
        w = np.full(k, 1 / k)
        for _ in range(iters):
            lw = L[:, g] + np.log(w + 1e-300)
            m = lw.max(1, keepdims=True); r = np.exp(lw - m); tot = r.sum(1, keepdims=True); r /= tot
            ll = float((np.log(tot[:, 0]) + m[:, 0]).sum())
            w = r.mean(0)
            g2 = np.argmax(r.T @ L, axis=1)
            if np.array_equal(g2, g): break
            g = g2
        if best is None or ll > best[0]: best = (ll, g.copy(), w.copy())
    return best

def em_pc(Ls, k, starts, iters=100):
    """Attempt 10: components (rate g_j, rho index q_j); Ls = list of N x G matrices, one per rho."""
    best = None
    for s in starts:
        g = np.array(sorted(np.searchsorted(P, np.clip(s, P[0], P[-1])))); q = np.zeros(k, int); w = np.full(k, 1 / k)
        for _ in range(iters):
            lw = np.stack([Ls[q[j]][:, g[j]] for j in range(k)], 1) + np.log(w + 1e-300)
            m = lw.max(1, keepdims=True); r = np.exp(lw - m); tot = r.sum(1, keepdims=True); r /= tot
            ll = float((np.log(tot[:, 0]) + m[:, 0]).sum()); w = r.mean(0)
            sc = np.stack([r.T @ L for L in Ls], 0)  # R x k x G
            flat = sc.reshape(len(Ls), k, -1).transpose(1, 0, 2).reshape(k, -1)
            best_i = np.argmax(flat, 1); q2, g2 = best_i // len(P), best_i % len(P)
            if np.array_equal(g2, g) and np.array_equal(q2, q): break
            g, q = g2, q2
        if best is None or ll > best[0]: best = (ll, g.copy(), w.copy(), q.copy())
    return best

def starts(a, d, k, rng, n_rand=2):
    v = np.sort(a / d); u = np.unique(np.round(v, 3))
    s = [[v[int((i + .5) * len(v) / k)] for i in range(k)], [u[int((i + .5) * len(u) / k)] for i in range(k)]]
    return s + [list(np.sort(rng.uniform(0.01, 1, k))) for _ in range(n_rand)]

def fit(a, d, k, rng, rhos=RHOS, cache=None):
    best = None
    for rho in rhos:
        L = cache[rho] if cache is not None and rho in cache else logpmf(a, d, rho)
        if cache is not None: cache[rho] = L
        ll, g, w = em(L, k, starts(a, d, k, rng))
        if best is None or ll > best[0]: best = (ll, P[g], w, rho)
    return best

POOL = None
def simulate(rates, w, rho, d, rng):
    if POOL is not None:
        comp = rng.choice(len(rates), size=len(d), p=w / w.sum()); p = rates[comp]
        zz = rng.choice(POOL, size=len(d))
        a = np.rint(d * p + zz * np.sqrt(d * p * (1 - p))).astype(int)
        return np.clip(a, 1, d.astype(int))
    out = np.zeros(len(d), int)
    comp = rng.choice(len(rates), size=len(d), p=w / w.sum())
    for i, (c, n) in enumerate(zip(comp, d)):
        p = rates[c]
        while out[i] == 0:
            q = rng.beta(p * (1 - rho) / rho, (1 - p) * (1 - rho) / rho) if rho > 0 else p
            out[i] = rng.binomial(int(n), q)
    return out

def load(path):
    rows = list(csv.DictReader(open(path), delimiter='\t'))
    ids, a, d, fitm, cn, z = [], [], [], [], [], []
    for r in rows:
        h = r['snv_hp'][-1] if r['snv_hp'] in ('HP1', 'HP2') else None
        zz = 0.0
        if h:
            o = '2' if h == '1' else '1'
            x, n = int(r['alt_hp' + h]), int(r['alt_hp' + h]) + int(r['ref_hp' + h])
            c = int(round(float(r.get('cn_hp' + h, '1')))); c2 = int(round(float(r.get('cn_hp' + o, '1'))))
            one = c == 1
            # HP depth ratio vs the integer copy numbers (attempt 2): own-HP share of reads ~ c / (c + c2)
            do = int(r['alt_hp' + o]) + int(r['ref_hp' + o]); tot = n + do
            if tot > 0 and c > 0 and c2 > 0:
                f = c / (c + c2); zz = abs(n / tot - f) / np.sqrt(f * (1 - f) / tot)
        else:
            x, n, one, c = int(r['alt_counts']), int(r['alt_counts']) + int(r['ref_counts']), False, 0
        ids.append((r['mutation_id'], r['sample_id'])); a.append(x); d.append(n); fitm.append(one and x > 0 and n > 0)
        cn.append(c); z.append(zz)
    return ids, np.array(a), np.array(d), np.array(fitm), np.array(cn), np.array(z)

def load_total(path):
    rows = list(csv.DictReader(open(path), delimiter='\t'))
    return (np.array([int(r['alt_counts']) for r in rows]), np.array([int(r['alt_counts']) + int(r['ref_counts']) for r in rows]))

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('out')
    ap.add_argument('--B', type=int, default=40); ap.add_argument('--alpha', type=float, default=0.05)
    ap.add_argument('--seed', type=int, default=0); ap.add_argument('--kmax', type=int, default=8)
    ap.add_argument('--fixrho', type=float, default=None)
    ap.add_argument('--null-pool', default=None, help='attempt 26: TSV of germline ref/alt; bootstrap nulls use its standardized residuals')
    ap.add_argument('--rho-trunk', action='store_true', help='attempt 24: only the highest-rate component uses --fixrho; others binomial')
    ap.add_argument('--rho-per-cluster', action='store_true', help='attempt 10: each cluster picks rho_k in {1,1.5,2,3} x --fixrho')
    ap.add_argument('--total', action='store_true', help='attempt 9: fit 1+1 SNVs on total counts, expected VAF = rate / 2')
    ap.add_argument('--rho-from-next', action='store_true', help='attempt 3: test K vs K+1 with both at the rho of the K+1 fit')
    ap.add_argument('--hpz', type=float, default=None, help='exclude from the fit SNVs whose HP depth ratio |z| > this')
    o = ap.parse_args(); rng = np.random.default_rng(o.seed)
    if o.null_pool:
        global POOL
        rr = np.loadtxt(o.null_pool, skiprows=1); dd = rr.sum(1); ok = dd >= 20
        POOL = ((rr[ok, 1] - dd[ok] / 2) / np.sqrt(dd[ok] / 4))
    if o.rho_per_cluster:
        return main_pc(o, rng)
    if o.rho_trunk:
        return main_trunk(o, rng)
    ids, a, d, fm, cn, z = load(o.inp)
    if o.hpz is not None: fm = fm & (z <= o.hpz)
    fa, fd = a[fm], d[fm]
    if o.total:
        # attempt 9: total counts of the fitted (1+1) SNVs; rates live on the grid of CCF, VAF = CCF / 2
        tot = load_total(o.inp)
        fa, fd = tot[0][fm], tot[1][fm]
        global P
        P = np.concatenate([np.linspace(0.0025, 0.9975, 399), [0.999]]) / 2
    rhos = RHOS if o.fixrho is None else np.array([o.fixrho])
    cache = {}
    cur = fit(fa, fd, 1, rng, rhos, cache); k = 1
    while k < o.kmax:
        nxt = fit(fa, fd, k + 1, rng, rhos, cache)
        if o.rho_from_next:
            cur = fit(fa, fd, k, rng, [nxt[3]], cache)
        stat = 2 * (nxt[0] - cur[0]); null = []
        for _ in range(o.B):
            sa = simulate(cur[1], cur[2], cur[3], fd, rng)
            f1 = fit(sa, fd, k + 1, rng, rhos)
            f0 = fit(sa, fd, k, rng, [f1[3]] if o.rho_from_next else rhos)
            null.append(2 * (f1[0] - f0[0]))
        if stat <= np.quantile(null, 1 - o.alpha): break
        cur, k = nxt, k + 1
    ll, rates, w, rho = cur
    if o.total: rates = rates * 2
    # assign every SNV by the untruncated posterior (own-HP counts; unphased at half rate)
    lab = []
    for (mid, sid), x, n, c in zip(ids, a, d, cn):
        if n == 0: lab.append(int(np.argmin(rates))); continue
        cc = max(c, 1) if c > 0 else 2  # unphased: total counts over two copies
        best = np.full(len(rates), -np.inf)
        for m in range(1, cc + 1):
            p = np.clip(rates * m / cc, 1e-4, 1 - 1e-4)
            best = np.maximum(best, x * np.log(p) + (n - x) * np.log1p(-p))
        lab.append(int(np.argmax(np.log(w + 1e-300) + best)))
    order = np.argsort(-rates); rank = {int(c): i for i, c in enumerate(order)}
    with open(o.out, 'w') as fh:
        fh.write('mutation_id\tsample_id\tcluster_id\n')
        for (mid, sid), c in zip(ids, lab): fh.write(f'{mid}\t{sid}\t{rank[c]}\n')
    print(f'K {k} rho {rho} rates {[round(float(x), 3) for x in rates[order]]}')

def main_trunk(o, rng):
    """Attempt 24: components share the rate grid; the highest-rate component uses rho, the others rho 0."""
    ids, a, d, fm, cn, z = load(o.inp); fa, fd = a[fm], d[fm]
    L0, L1 = logpmf(fa, fd, 0.0), logpmf(fa, fd, o.fixrho)
    def em_t(L0, L1, k, st, iters=100):
        best = None
        for s0 in st:
            g = np.array(sorted(np.searchsorted(P, np.clip(s0, P[0], P[-1])))); w = np.full(k, 1 / k)
            for _ in range(iters):
                top = int(np.argmax(g))
                lw = np.stack([(L1 if j == top else L0)[:, g[j]] for j in range(k)], 1) + np.log(w + 1e-300)
                m = lw.max(1, keepdims=True); r = np.exp(lw - m); tot = r.sum(1, keepdims=True); r /= tot
                ll = float((np.log(tot[:, 0]) + m[:, 0]).sum()); w = r.mean(0)
                g2 = np.array([np.argmax(r[:, j] @ (L1 if j == top else L0)) for j in range(k)])
                if np.array_equal(g2, g): break
                g = g2
            if best is None or ll > best[0]: best = (ll, P[g], w.copy())
        return best
    def fitk(aa, k, L0_, L1_): return em_t(L0_, L1_, k, starts(aa, fd, k, rng))
    def sim(rates, w):
        out = np.zeros(len(fd), int); top = int(np.argmax(rates)); comp = rng.choice(len(rates), size=len(fd), p=w / w.sum())
        for i, c in enumerate(comp):
            p = rates[c]; rho = o.fixrho if c == top else 0.0
            while out[i] == 0:
                q = rng.beta(p * (1 - rho) / rho, (1 - p) * (1 - rho) / rho) if rho > 0 else p
                out[i] = rng.binomial(int(fd[i]), q)
        return out
    cur = fitk(fa, 1, L0, L1); k = 1
    while k < o.kmax:
        nxt = fitk(fa, k + 1, L0, L1); stat = 2 * (nxt[0] - cur[0]); null = []
        for _ in range(o.B):
            sa = sim(cur[1], cur[2]); A0, A1 = logpmf(sa, fd, 0.0), logpmf(sa, fd, o.fixrho)
            null.append(2 * (fitk(sa, k + 1, A0, A1)[0] - fitk(sa, k, A0, A1)[0]))
        if stat <= np.quantile(null, 1 - o.alpha): break
        cur, k = nxt, k + 1
    ll, rates, w = cur
    lab = []
    for x, n in zip(a, d):
        if n == 0: lab.append(int(np.argmin(rates))); continue
        p = np.clip(rates, 1e-4, 1 - 1e-4); lab.append(int(np.argmax(np.log(w + 1e-300) + x * np.log(p) + (n - x) * np.log1p(-p))))
    order = np.argsort(-rates); rank = {int(c): i for i, c in enumerate(order)}
    with open(o.out, 'w') as fh:
        fh.write('mutation_id\tsample_id\tcluster_id\n')
        for (mid, sid), c in zip(ids, lab): fh.write(f'{mid}\t{sid}\t{rank[c]}\n')
    print(f'K {k} rates {[round(float(x), 3) for x in rates[order]]} trunk rho {o.fixrho}')

def main_pc(o, rng):
    ids, a, d, fm, cn, z = load(o.inp); fa, fd = a[fm], d[fm]
    mult = [1, 1.5, 2, 3]; rhos = [o.fixrho * m for m in mult]
    Lc = [logpmf(fa, fd, r) for r in rhos]
    def fitk(L, aa, k):
        ll, g, w, q = em_pc(L, k, starts(aa, fd, k, rng)); return ll, P[g], w, q
    cur = fitk(Lc, fa, 1); k = 1
    while k < o.kmax:
        nxt = fitk(Lc, fa, k + 1); stat = 2 * (nxt[0] - cur[0]); null = []
        for _ in range(o.B):
            sa = np.zeros(len(fd), int); comp = rng.choice(k, size=len(fd), p=cur[2] / cur[2].sum())
            for i, c in enumerate(comp):
                p = cur[1][c]; rho = rhos[cur[3][c]]
                while sa[i] == 0:
                    qq = rng.beta(p * (1 - rho) / rho, (1 - p) * (1 - rho) / rho); sa[i] = rng.binomial(int(fd[i]), qq)
            Ls = [logpmf(sa, fd, r) for r in rhos]
            null.append(2 * (fitk(Ls, sa, k + 1)[0] - fitk(Ls, sa, k)[0]))
        if stat <= np.quantile(null, 1 - o.alpha): break
        cur, k = nxt, k + 1
    ll, rates, w, q = cur
    lab = []
    for x, n in zip(a, d):
        if n == 0: lab.append(int(np.argmin(rates))); continue
        p = np.clip(rates, 1e-4, 1 - 1e-4); lab.append(int(np.argmax(np.log(w + 1e-300) + x * np.log(p) + (n - x) * np.log1p(-p))))
    order = np.argsort(-rates); rank = {int(c): i for i, c in enumerate(order)}
    with open(o.out, 'w') as fh:
        fh.write('mutation_id\tsample_id\tcluster_id\n')
        for (mid, sid), c in zip(ids, lab): fh.write(f'{mid}\t{sid}\t{rank[c]}\n')
    print(f'K {k} rates {[round(float(x), 3) for x in rates[order]]} rho_k {[rhos[int(q[c])] for c in order]}')

if __name__ == '__main__':
    main()
