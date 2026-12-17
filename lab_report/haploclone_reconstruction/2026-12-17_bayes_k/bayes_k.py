"""How many clusters? Fixed-alpha bootstrap test vs Bayes decision vs oracle, on own-HP counts (2026-12-17).

User 2026-12-17: 「動態調整門檻，依照不同資料」「我要的就是幾群」「先用 3 個 clone 的，模擬 50 棵樹」.
Same 50 balanced trees as page 8 (3 clones incl. trunk, 1000 SNV, purity 1, 40x, 1+1, no noise).
Observation per SNV: (alt, depth) on its own HP (HP1/HP2 SNVs with depth > 0); binomial mixture over clusters, rate = CCF.

Arms (all on the same EM fits and the same simulated replicates):
  fixed  : forward selection, add a cluster if 2*dLL > 95% quantile of LR under the K-cluster fit (= haploclone-style test, alpha 0.05)
  bayes  : forward selection, add a cluster if the observed LR is more likely under the (K+1)-cluster fit than under the K-cluster fit
           (equal prior 1/2; densities = Gaussian KDE of LR over B replicates of each). The cut point moves with the data.
  oracle : K=2 vs K=3 only, alternative = TRUE rates/weights (EM-refined from truth), same Bayes rule -> ceiling for any rule on this data.
usage: python3 bayes_k.py <seed> [B]   -> prints one TSV line
"""
import sys, csv, collections
import numpy as np
from scipy.stats import gaussian_kde

F = '/bip8_disk/boyu114/feature_eval_20261212_data/'
KMAX = 5

def load(s):
    I = f'{F}pairs/s{s}/in'
    tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{I}/truth.tsv'), delimiter='\t')}
    tr = {r['clone']: float(r['true_ccf']) for r in csv.DictReader(open(f'{I}/truth_tree.tsv'), delimiter='\t')}
    a, n, lab = [], [], []
    for r in csv.DictReader(open(f'{I}/data_hp.tsv'), delimiter='\t'):
        h = r['snv_hp']
        if h in ('HP1', 'HP2'):
            x, rf = int(r['alt_' + h.lower()]), int(r['ref_' + h.lower()])
            if x + rf:
                a.append(x); n.append(x + rf); lab.append(tc[r['mutation_id']])
    return np.array(a, float), np.array(n, float), lab, tr

def comp_ll(a, n, rates):  # [N, K] log-binomial without the combinatorial term (cancels in LR)
    r = np.clip(rates, 1e-6, 1 - 1e-6)
    return a[:, None] * np.log(r)[None, :] + (n - a)[:, None] * np.log1p(-r)[None, :]

def em(a, n, rates, w, it=200):
    rates, w = np.array(rates, float), np.array(w, float)
    for _ in range(it):
        L = comp_ll(a, n, rates) + np.log(np.maximum(w, 1e-300))[None, :]
        m = L.max(1, keepdims=True); P = np.exp(L - m); P /= P.sum(1, keepdims=True)
        w = P.mean(0)
        rates = (P * a[:, None]).sum(0) / np.maximum((P * n[:, None]).sum(0), 1e-12)
    L = comp_ll(a, n, rates) + np.log(np.maximum(w, 1e-300))[None, :]
    m = L.max(1); ll = float((m + np.log(np.exp(L - m[:, None]).sum(1))).sum())
    return rates, w, ll

def fit(a, n, K, prev=None):
    """best of several starts: quantiles of the VAF, and splits of each cluster of the (K-1) fit"""
    v = a / n; starts = []
    q = np.quantile(v, (np.arange(K) + 0.5) / K); starts.append((q, np.full(K, 1 / K)))
    if prev is not None:
        r0, w0 = prev
        for j in range(len(r0)):
            for d in (0.03, 0.08):
                r = np.append(r0, min(1, r0[j] + d)); r[j] = max(0, r0[j] - d)
                ww = np.append(w0, w0[j] / 2); ww[j] = w0[j] / 2
                starts.append((r, ww))
            for frac in (0.05, 0.2):  # small new cluster near an existing one
                for d in (-0.1, 0.1):
                    r = np.append(r0, np.clip(r0[j] + d, 0, 1)); ww = np.append(w0, w0[j] * frac); ww[j] = w0[j] * (1 - frac)
                    starts.append((r, ww))
    best = None
    for r, ww in starts:
        res = em(a, n, r, ww)
        if best is None or res[2] > best[2]: best = res
    return best

def sim(n, rates, w, rng):
    z = rng.choice(len(w), size=len(n), p=w / w.sum())
    return rng.binomial(n.astype(int), np.clip(rates[z], 0, 1)).astype(float)

def lr_stats(n, model, K, rng, B):
    """LR(K+1 vs K) on B replicates drawn from `model`"""
    out = []
    for _ in range(B):
        a = sim(n, model[0], model[1], rng)
        fk = fit(a, n, K, None if K == 1 else None)
        fk1 = fit(a, n, K + 1, (fk[0], fk[1]))
        out.append(2 * (fk1[2] - fk[2]))
    return np.array(out)

def bayes_rule(lr, null, alt):
    if np.ptp(alt) < 1e-9 or np.ptp(null) < 1e-9:
        return lr > np.median(np.concatenate([null, alt]))
    return gaussian_kde(alt)(lr)[0] > gaussian_kde(null)(lr)[0]

def select(a, n, rng, B):
    fits = {1: fit(a, n, 1)}
    kf = kb = None; trace = []
    for K in range(1, KMAX):
        fits[K + 1] = fit(a, n, K + 1, (fits[K][0], fits[K][1]))
        lr = 2 * (fits[K + 1][2] - fits[K][2])
        null = lr_stats(n, fits[K], K, rng, B)
        alt = lr_stats(n, fits[K + 1], K, rng, B)
        f_add = lr > np.quantile(null, 0.95); b_add = bayes_rule(lr, null, alt)
        trace.append(f'K{K}:lr={lr:.1f},q95={np.quantile(null, .95):.1f},altmed={np.median(alt):.1f}')
        if kf is None and not f_add: kf = K
        if kb is None and not b_add: kb = K
        if kf is not None and kb is not None: break
    return kf or KMAX, kb or KMAX, trace, fits

def main():
    s = int(sys.argv[1]); B = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    rng = np.random.default_rng(1000 + s)
    a, n, lab, tr = load(s)
    kf, kb, trace, fits = select(a, n, rng, B)
    # oracle: K=2 fit vs truth (3 clusters, EM-refined from the true rates/weights)
    cnt = collections.Counter(lab); cl = sorted(tr, key=lambda c: -tr[c])
    tw = np.array([cnt[c] for c in cl], float); tw /= tw.sum()
    f2 = fits.get(2) or fit(a, n, 2, (fits[1][0], fits[1][1]))
    ft = em(a, n, [tr[c] for c in cl], tw)
    lr_o = 2 * (ft[2] - f2[2])
    null = lr_stats(n, f2, 2, rng, B); alt = lr_stats(n, ft, 2, rng, B)
    ko = 3 if bayes_rule(lr_o, null, alt) else 2
    sizes = '/'.join(str(cnt[c]) for c in cl); ccf = '/'.join(f'{tr[c]:.3f}' for c in cl)
    print(f'{s}\t{kf}\t{kb}\t{ko}\t{lr_o:.1f}\t{ccf}\t{sizes}\t{";".join(trace)}', flush=True)

if __name__ == '__main__':
    main()
