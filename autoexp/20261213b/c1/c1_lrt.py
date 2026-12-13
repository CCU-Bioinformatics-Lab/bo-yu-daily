"""C1: is '3 clones merged into 2' a K-selection problem? Binomial mixture LRT (K vs K+1) on own-HP VAF, parametric bootstrap.
usage: python3 c1_lrt.py [B=200] [s1,s2,...] > /bip8_disk/boyu114/autoexp_20261213b_data/c1/results.tsv"""
import sys, csv, glob, collections, json
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261213b/bin')
from score import score
R = '/bip8_disk/boyu114/autoexp_20261213b_data/r1/L36'
B = int(sys.argv[1]) if len(sys.argv) > 1 else 200
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
EPS = 1e-4

def loglik_mat(x, n, p):  # N x K binomial log-lik (without combinatorial constant)
    p = np.clip(p, EPS, 1 - EPS)
    return x[:, None] * np.log(p)[None] + (n - x)[:, None] * np.log1p(-p)[None]

def em(x, n, p0, w0, iters=400, tol=1e-5):
    p, w = p0.astype(float).copy(), w0.astype(float).copy(); prev = -np.inf
    for _ in range(iters):
        L = loglik_mat(x, n, p) + np.log(np.maximum(w, 1e-300))[None]
        m = L.max(1, keepdims=True); ll = float((m[:, 0] + np.log(np.exp(L - m).sum(1))).sum())
        r = np.exp(L - m); r /= r.sum(1, keepdims=True)
        w = r.mean(0); p = (r * x[:, None]).sum(0) / np.maximum((r * n[:, None]).sum(0), 1e-12)
        if ll - prev < tol: break
        prev = ll
    return ll, p, w, r

def fit(x, n, K, rng, nstart=8, oracle=None, base=None, gen=None):
    """best of: quantile start, random starts, split starts from the (K-1) fit `base`, generating params `gen` (bootstrap)."""
    v = x / np.maximum(n, 1); starts = [(np.quantile(v, (np.arange(K) + .5) / K), np.ones(K) / K)]
    for _ in range(nstart - 1): starts.append((rng.uniform(0.02, 0.98, K), rng.dirichlet(np.ones(K))))
    if base is not None:
        bp, bw = base
        for j in range(len(bp)):
            for dlt in (0.02, 0.05):
                starts.append((np.concatenate([np.delete(bp, j), [min(bp[j] + dlt, .999), max(bp[j] - dlt, .001)]]),
                               np.concatenate([np.delete(bw, j), [bw[j] / 2, bw[j] / 2]])))
    if gen is not None: starts.append(gen)
    res_no = None
    for p0, w0 in starts:
        f = em(x, n, p0, w0)
        if res_no is None or f[0] > res_no[0]: res_no = f
    res_or = res_no
    if oracle is not None:
        f = em(x, n, *oracle)
        if f[0] > res_or[0]: res_or = f
    return res_no, res_or

def chain(x, n, Kmax, rng, nstart, gen=None):
    """fits K=1..Kmax, each seeded with splits of the previous best; gen=(K,p,w) adds the generating params as a start."""
    fits = {}; prev = None
    for K in range(1, Kmax + 1):
        g = gen[1:] if gen is not None and gen[0] == K else None
        f, _ = fit(x, n, K, rng, nstart, base=prev, gen=g); fits[K] = f; prev = (f[1], f[2])
    return fits

def task(s):
    W = f'{R}/{s}'
    d = [r for r in tsv(f'{W}/in/data_hp.tsv')]
    x = np.array([int(r['alt_hp1'] if r['snv_hp'] == 'HP1' else r['alt_hp2']) for r in d], float)
    n = x + np.array([int(r['ref_hp1'] if r['snv_hp'] == 'HP1' else r['ref_hp2']) for r in d], float)
    keep = n > 0; x, n = x[keep], n[keep]; ids = [r['mutation_id'] for r, k in zip(d, keep) if k]
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    tccf = {r['clone']: float(r['true_ccf']) for r in tsv(f'{W}/in/truth_tree.tsv')}
    lab = np.array([tc[m] for m in ids]); clones = sorted(set(lab), key=lambda c: -tccf[c]); kt = len(clones)
    sc = {a: score(W, a) for a in ('base_h1', 'base_h4', 'base_h5')}
    kis = [v['ki'] for v in sc.values()]; kmaj = collections.Counter(kis).most_common(1)[0]
    kmaj = kmaj[0] if kmaj[1] >= 2 else None
    # merged pair in majority arm: the inferred cluster holding >=2 true clones (by majority)
    merged = ''
    arm = next(a for a, v in sc.items() if v['ki'] == kmaj) if kmaj else 'base_h1'
    ic = {r['mutation_id']: r['clone_id'] for r in tsv(f'{W}/{arm}_map.tsv')}
    bt = collections.defaultdict(collections.Counter)
    for m, c in ic.items(): bt[tc[m]][c] += 1
    tm = collections.defaultdict(list)
    for t, cnt in bt.items(): tm[cnt.most_common(1)[0][0]].append(t)
    mg = [sorted(v, key=lambda t: -tccf[t]) for v in tm.values() if len(v) >= 2]
    if mg: merged = '+'.join(f'{t}:{tccf[t]:.3f}' for t in mg[0])
    # oracle start for truth K: true clone empirical VAF means and proportions
    orc = (np.array([x[lab == c].sum() / n[lab == c].sum() for c in clones]), np.array([(lab == c).mean() for c in clones]))
    rng = np.random.default_rng(int(s[1:]))
    out = dict(seed=s, kt=kt, ki=kis, kmaj=kmaj, merged=merged, true_ccf=[round(tccf[c], 3) for c in clones],
               emp_vaf=[round(v, 3) for v in orc[0]], sizes=[int((lab == c).sum()) for c in clones])
    fits = chain(x, n, kt + 1, rng, 8)
    for K in (kt - 1, kt):  # tests K vs K+1
        llK, pK, wK, _ = fits[K]
        nK1 = fits[K + 1]
        oK1 = nK1
        if K + 1 == kt:
            f = em(x, n, *orc)
            if f[0] > nK1[0]: oK1 = f
        lr_no = 2 * (nK1[0] - llK); lr_or = 2 * (oK1[0] - llK)
        null = []
        for b in range(B):
            z = rng.choice(K, size=len(n), p=wK); xb = rng.binomial(n.astype(int), np.clip(pK[z], EPS, 1 - EPS)).astype(float)
            fb = chain(xb, n, K + 1, rng, 3, gen=(K, pK, wK)); null.append(2 * (fb[K + 1][0] - fb[K][0]))
        null = np.array(null)
        pv = lambda lr: (1 + (null >= lr - 1e-6).sum()) / (B + 1)
        o = dict(lr_no=round(lr_no, 2), p_no=round(pv(lr_no), 4), lr_or=round(lr_or, 2), p_or=round(pv(lr_or), 4),
                 null95=round(float(np.quantile(null, .95)), 2), pK1_no=np.round(np.sort(nK1[1])[::-1], 3).tolist(),
                 pK1_or=np.round(np.sort(oK1[1])[::-1], 3).tolist())
        if K + 1 == kt:  # does K+1 fit recover the true split? one-to-one by posterior argmax
            for tag, f in (('no', nK1), ('or', oK1)):
                a = f[3].argmax(1); bi = collections.defaultdict(collections.Counter); btt = collections.defaultdict(collections.Counter)
                for c, t in zip(a, lab): bi[c][t] += 1; btt[t][c] += 1
                im = {c: v.most_common(1)[0][0] for c, v in bi.items()}; tmm = {t: v.most_common(1)[0][0] for t, v in btt.items()}
                o[f'o2o_{tag}'] = int(len(bi) == kt and len(set(im.values())) == kt and len(set(tmm.values())) == kt)
        out[f'K{K}v{K+1}'] = o
    return out

if __name__ == '__main__':
    seeds = sys.argv[2].split(',') if len(sys.argv) > 2 else sorted((p.split('/')[-1] for p in glob.glob(f'{R}/s*')), key=lambda s: int(s[1:]))
    with Pool(20) as pool:
        for o in pool.imap(task, seeds): print(json.dumps(o), flush=True)
