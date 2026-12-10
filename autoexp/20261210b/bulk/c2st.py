"""Exploration probe (borrowed: classifier two-sample test, Lopez-Paz & Oquab 2017): can a classifier tell real
trunk-like sites from simulated ones? Sites: balanced, >= 3 phased alt, carrying depth >= 8, hVAF > 0.8.
Features: hVAF, carrying depth / line median, other-HP depth / line median, ref_c >= 1, ref_c >= 2, alt on other HP >= 1,
(1 - hVAF) * carrying depth. Logistic regression (numpy Newton, L2), trained on 5 lines (real vs sim, balanced per line),
AUC on the held-out line. AUC 0.5 = indistinguishable. Also per-feature standardized coefficient (pooled fit).
usage: c2st.py <sim cfg in autoexp_20261210b_data/simbulk>"""
import sys, random, numpy as np
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261210/bulk_eval'); import stats
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'; Q = '/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/'
O = '/bip8_disk/boyu114/autoexp_20261210b_data/simbulk'
T = {'HG008': Q + 'HG008.snv.tsv.gz', 'HCC1395': P + 'HCC1395.snv.tsv.gz', 'H2009': P + 'H2009.snv.tsv.gz',
     'HCC1937': P + 'HCC1937.snv.tsv.gz', 'H1437': P + 'H1437.snv.tsv.gz', 'COLO829': Q + 'COLO829.snv.tsv.gz'}
NAMES = ['hVAF', 'depth_c', 'depth_o', 'ref>=1', 'ref>=2', 'mistag>=1', 'ref_count']
def feats(rows):
    out = []
    for r in rows:
        if not r['balanced']: continue
        a1, a2 = r['hp1_alt'], r['hp2_alt']
        if a1 + a2 < 3: continue
        c, o = ('1', '2') if a1 >= a2 else ('2', '1')
        ac, rc = r['hp' + c + '_alt'], r['hp' + c + '_ref']; dc = ac + rc; do = r['hp' + o + '_alt'] + r['hp' + o + '_ref']
        if dc < 8 or ac / dc <= 0.8: continue
        out.append([ac / dc, dc, do, rc >= 1, rc >= 2, r['hp' + o + '_alt'] >= 1, rc])
    X = np.array(out, float); med = np.median(X[:, 1]); X[:, 1] /= med; X[:, 2] /= med
    return X
def fit(X, y, lam=1.0):
    X = np.c_[np.ones(len(X)), X]; w = np.zeros(X.shape[1])
    for _ in range(50):
        p = 1 / (1 + np.exp(-X @ w)); g = X.T @ (p - y) + lam * np.r_[0, w[1:]]
        H = (X * (p * (1 - p))[:, None]).T @ X + lam * np.diag(np.r_[0, np.ones(len(w) - 1)])
        w -= np.linalg.solve(H, g)
    return w
def auc(s, y):
    o = np.argsort(s); r = np.empty(len(s)); r[o] = np.arange(1, len(s) + 1)
    n1 = y.sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
cfg = sys.argv[1]; rng = np.random.default_rng(1)
D = {}
for l, p in T.items():
    R = feats(stats.read_real(p)); S = np.vstack([feats(stats.read_sim(f'{O}/{l}_{cfg}_s{s}/diplosim.tsv')) for s in (1, 2, 3)])
    n = min(len(R), len(S), 3000); R = R[rng.choice(len(R), n, replace=False)]; S = S[rng.choice(len(S), n, replace=False)]
    D[l] = (np.r_[R, S], np.r_[np.ones(n), np.zeros(n)])
allX = np.vstack([D[l][0] for l in T]); mu, sd = allX.mean(0), allX.std(0) + 1e-9
print('cfg', cfg)
for l in T:
    Xtr = np.vstack([D[k][0] for k in T if k != l]); ytr = np.r_[tuple(D[k][1] for k in T if k != l)]
    w = fit((Xtr - mu) / sd, ytr); Xte, yte = D[l]
    s = np.c_[np.ones(len(Xte)), (Xte - mu) / sd] @ w
    print(f'  held-out {l}: n={len(yte)//2} AUC={auc(s, yte):.3f}')
w = fit((allX - mu) / sd, np.r_[tuple(D[k][1] for k in T)])
print('  pooled coefficients (real = positive):', ', '.join(f'{n} {c:+.2f}' for n, c in zip(NAMES, w[1:])))
for i, n in enumerate(NAMES):
    print(f'  mean {n}: real {np.mean([D[l][0][D[l][1]==1, i].mean() for l in T]):.3f} sim {np.mean([D[l][0][D[l][1]==0, i].mean() for l in T]):.3f}')
