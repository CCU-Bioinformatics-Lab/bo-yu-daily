#!/usr/bin/env python3
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
"""Haplotype-aware CCF mixture clustering. usage: ccfmix.py <in dir> <out tsv> [opts as k=v]"""
import sys, csv, numpy as np
from scipy.stats import binom
from scipy.special import gammaln
A = dict(a.split('=') for a in sys.argv[3:])
PEN = float(A.get('pen', 1.0)); KMAX = int(A.get('kmax', 8)); MINW = float(A.get('minw', 0.0))
ANCH = int(A.get('anch', 0)); SEL = A.get('sel', 'bic'); OD = float(A.get('od', 0)); AW = float(A.get('aw', 1))
I, OUT = sys.argv[1], sys.argv[2]
R = list(csv.DictReader(open(f'{I}/data_hp.tsv'), delimiter='\t'))
PH = sorted(set(round(float(r['seg_phi']), 4) for r in R if float(r['seg_phi']) > 0))
G = np.unique(np.round(np.concatenate([np.arange(0.01, 1.0001, 0.005), PH, [1 - x for x in PH]]), 4)); nG = len(G)
n = len(R); LL = np.full((n, nG), -1e9); phis = set(); FB = np.full((n, nG), 0.5); NN = np.zeros(n, int)
def lbin(k, N, f):
    f = np.clip(f, 1e-4, 1 - 1e-4)
    if OD > 0:  # beta-binomial with concentration OD
        a, b = f * OD, (1 - f) * OD
        return gammaln(N+1)-gammaln(k+1)-gammaln(N-k+1)+gammaln(k+a)+gammaln(N-k+b)-gammaln(N+a+b)+gammaln(a+b)-gammaln(a)-gammaln(b)
    return binom.logpmf(k, N, f)
for i, r in enumerate(R):
    p = float(r['tumour_content']); h = r['snv_hp'][-1]
    if r['snv_hp'] in ('HP1', 'HP2'):
        alt = int(r[f'alt_hp{h}']); N = alt + int(r[f'ref_hp{h}'])
        ah = int(r[f'seg_a{h}']); bh = int(r[f'seg_b{h}'])
        hap = True
    else:
        alt = int(r['alt_counts']); N = alt + int(r['ref_counts']); hap = False
    phi = float(r['seg_phi'])
    if phi > 0: phis.update([phi, 1 - phi])
    if not hap:
        a = int(r['seg_a1']) + int(r['seg_a2']); b = int(r['seg_b1']) + int(r['seg_b2']); norm = 2
    else:
        a, b, norm = ah, bh, 1
    den = (1 - p) * norm + p * ((1 - phi) * a + phi * b)
    best = np.full(nG, -1e9)
    cands = []  # list of (mask, f array)
    ma_opts = sorted(set([1, a])) if a >= 1 else [0]
    mb_opts = sorted(set(range(0, b + 1))) if True else []
    # A: SNV ancestral to b clade (c >= phi)
    for ma in ma_opts:
        for mb in mb_opts:
            if ma == 0 and mb == 0: continue
            f = p * ((G - phi) * ma + phi * mb) / den
            m = G >= phi - 1e-9
            if phi == 0: m = np.ones(nG, bool)
            cands.append((m, f))
    if phi > 0:
        for mb in sorted(set([1, b])) if b >= 1 else []:
            cands.append((G <= phi + 1e-9, p * G * mb / den))
        for ma in ma_opts:
            if ma: cands.append((G <= 1 - phi + 1e-9, p * G * ma / den))
    for m, f in cands:
        v = lbin(alt, N, f); up = m & (v > best); FB[i] = np.where(up, f, FB[i]); best = np.where(up, v, best)
    LL[i] = best; NN[i] = N
def em(K, init):
    mu = np.array(init); w = np.ones(K) / K
    for it in range(200):
        lp = LL[:, mu] + np.log(w)
        mx = lp.max(1, keepdims=True); z = np.exp(lp - mx); s = z.sum(1, keepdims=True); r = z / s
        ll = (mx[:, 0] + np.log(s[:, 0])).sum()
        w = r.mean(0) + 1e-12
        nm = np.argmax(r.T @ LL, axis=1)
        if np.array_equal(nm, mu): break
        mu = nm
    return ll, mu, w, r
rng = np.random.default_rng(0)
gi = lambda x: int(np.argmin(abs(G - x)))
def em_fixed(fixed, nfree, tries=int(A.get('tries', 6))):
    best = None
    for t in range(tries if nfree else 1):
        free = list(rng.choice(nG, nfree, replace=False)) if nfree else []
        mu = np.array(fixed + free); K = len(mu); w = np.ones(K) / K
        for it in range(300):
            lp = LL[:, mu] + np.log(w); mx = lp.max(1, keepdims=True); z = np.exp(lp - mx); sm = z.sum(1, keepdims=True); r = z / sm
            ll = (mx[:, 0] + np.log(sm[:, 0])).sum(); wn = r.mean(0) + 1e-12
            nm = mu.copy()
            if nfree: nm[len(fixed):] = np.argmax(r[:, len(fixed):].T @ LL, axis=1)
            if A.get('soft'):  # R5 (autoexp 20261212): anchored centres may move within +-soft of their anchor (trunk stays 1.0)
                for k in range(1, len(fixed)):
                    win = np.where(np.abs(G - G[fixed[k]]) <= float(A['soft']))[0]
                    nm[k] = win[np.argmax(r[:, k] @ LL[:, win])]
            if np.array_equal(nm, mu) and np.allclose(wn, w, atol=1e-6): w = wn; break
            mu = nm; w = wn
        if best is None or ll > best[0]: best = (ll, mu, w, r)
    return best
if A.get('mode') == 'anch2':
    import itertools
    PHd = PH  # distinct anchor values
    if A.get('merge'):  # R2 (autoexp 20261212): merge phi values closer than `merge` (single linkage), SNV-count-weighted mean
        _cnt = {}
        for r in R:
            p = round(float(r['seg_phi']), 4)
            if p > 0: _cnt[p] = _cnt.get(p, 0) + 1
        grp = [[PH[0]]] if PH else []
        for x in PH[1:]:
            if x - grp[-1][-1] < float(A['merge']): grp[-1].append(x)
            else: grp.append([x])
        PHd = [round(sum(v * _cnt[v] for v in g) / sum(_cnt[v] for v in g), 4) for g in grp]
        sys.stderr.write(f"merge {len(PH)} -> {len(PHd)} anchors {PHd}\n")
    cand = []
    FMAX = int(A.get('fmax', 2)); FP = float(A.get('fpen', 2.0))
    for ori in itertools.product([0, 1, 2] if A.get('drop') else [0, 1], repeat=len(PHd)):  # 0=phi,1=1-phi,2=drop
        fixed = [nG - 1] + [gi(x if o == 0 else 1 - x) for x, o in zip(PHd, ori) if o < 2]
        for nf in range(0, FMAX + 1):
            ll, mu, w, r = em_fixed(fixed, nf)
            K = len(mu); lab = (LL[:, mu] + AW * np.log(w)).argmax(1); nk = np.bincount(lab, minlength=K)
            sc = ll - PEN * 0.5 * np.log(n) * ((K - 1) + FP * nf + float(A.get('dpen', 0)) * sum(o == 2 for o in ori))
            if K > 1 and nk[1:].min() < MINW * n: sc = -np.inf
            sc += float(A.get('dir', 0)) * np.log(np.maximum(w, 1e-6)).sum()
            cand.append((sc, K, ori, nf, mu, w, lab))
    cand.sort(key=lambda x: -x[0]); sc, K, ori, nf, mu, w, lab = cand[0]
    if A.get('boot'):
        AWS = [0, 0.25, 0.5, 0.75, 1, 1.5, 2]; sco = np.zeros(len(AWS)); brng = np.random.default_rng(1)
        Fk = np.clip(FB[:, mu], 1e-4, 1 - 1e-4)
        for b in range(int(A.get('boot'))):
            z = brng.choice(K, n, p=w / w.sum()); alt = brng.binomial(NN, Fk[np.arange(n), z])
            L2 = binom.logpmf(alt[:, None], NN[:, None], Fk)
            for j, aw in enumerate(AWS):
                lb = (L2 + aw * np.log(w)).argmax(1)
                tab = np.zeros((K, K)); np.add.at(tab, (z, lb), 1)
                rows = [k for k in range(K) if tab[k].sum() > 0]; cols = [k for k in range(K) if tab[:, k].sum() > 0]
                tm = [tab[k].argmax() for k in rows]; cm = [tab[:, k].argmax() for k in cols]
                sco[j] += len(rows) == len(cols) == K and len(set(tm)) == len(tm) and len(set(cm)) == len(cm)
        ab = AWS[int(np.argmax(sco + 1e-3 * (np.array(AWS) == 0.5)))]; bias = ab * np.log(w)
        if A.get('cd'):
            sims = []
            for b in range(int(A.get('boot'))):
                z = brng.choice(K, n, p=w / w.sum()); alt = brng.binomial(NN, Fk[np.arange(n), z])
                sims.append((z, binom.logpmf(alt[:, None], NN[:, None], Fk)))
            def ev(bv):
                t = 0
                for z, L2 in sims:
                    lb = (L2 + bv).argmax(1); tab = np.zeros((K, K)); np.add.at(tab, (z, lb), 1)
                    rows = [k for k in range(K) if tab[k].sum() > 0]; cols = [k for k in range(K) if tab[:, k].sum() > 0]
                    tm = [tab[k].argmax() for k in rows]; cm = [tab[:, k].argmax() for k in cols]
                    t += len(rows) == len(cols) == K and len(set(tm)) == len(tm) and len(set(cm)) == len(cm)
                return t
            cur = ev(bias)
            for rnd in range(2):
                for k in range(1, K):
                    for d in [-2, -1, -0.5, 0.5, 1, 2]:
                        bv = bias.copy(); bv[k] += d; v = ev(bv)
                        if v > cur: cur, bias = v, bv
            sys.stderr.write(f"cd sco={cur} bias={np.round(bias,2)}\n")
        lab = (LL[:, mu] + bias).argmax(1)
        sys.stderr.write(f"boot aw={ab} sco={sco}\n")
    with open(OUT, 'w') as fo:
        fo.write('mutation_id\tsample_id\tcluster_id\n')
        for i, x in enumerate(R): fo.write(f"{x['mutation_id']}\tS1\t{lab[i]}\n")
    sys.stderr.write(f"K={K} ori={ori} nf={nf} mu={G[mu]} w={np.round(w,3)} nk={np.bincount(lab,minlength=K)}\n"); sys.exit()
anc = [int(np.argmin(abs(G - x))) for x in phis]
res = {}
for K in range(1, KMAX + 1):
    bestr = None
    for t in range(30):
        if t == 0: init = np.linspace(nG - 1, 10, K).astype(int)
        else:
            init = list(rng.choice(nG, K, replace=False))
            init[0] = nG - 1
            if ANCH and anc and t % 2: 
                for j, x in enumerate(rng.permutation(anc)[:K - 1]): init[j + 1] = x
        init = np.array(sorted(set(init)) if len(set(init)) == K else init)
        out = em(K, init)
        if bestr is None or out[0] > bestr[0]: bestr = out
    res[K] = bestr
def score(K):
    ll, mu, w, r = res[K]
    lab = (LL[:, mu] + AW * np.log(w)).argmax(1); nk = np.bincount(lab, minlength=K)
    if K > 1 and (nk.min() < MINW * n or len(set(mu)) < K): return -np.inf
    return ll - PEN * 0.5 * (2 * K - 1) * np.log(n)
Kb = max(res, key=score)
ll, mu, w, r = res[Kb]; lab = (LL[:, mu] + AW * np.log(w)).argmax(1)
if A.get('boot'):  # R3 (autoexp 20261212): bootstrap-chosen assignment bias also for free centres (copied from anch2)
    K = len(mu); AWS = [0, 0.25, 0.5, 0.75, 1, 1.5, 2]; sco = np.zeros(len(AWS)); brng = np.random.default_rng(1)
    Fk = np.clip(FB[:, mu], 1e-4, 1 - 1e-4)
    for b in range(int(A.get('boot'))):
        z = brng.choice(K, n, p=w / w.sum()); alt = brng.binomial(NN, Fk[np.arange(n), z])
        L2 = binom.logpmf(alt[:, None], NN[:, None], Fk)
        for j, aw in enumerate(AWS):
            lb = (L2 + aw * np.log(w)).argmax(1)
            tab = np.zeros((K, K)); np.add.at(tab, (z, lb), 1)
            rows = [k for k in range(K) if tab[k].sum() > 0]; cols = [k for k in range(K) if tab[:, k].sum() > 0]
            tm = [tab[k].argmax() for k in rows]; cm = [tab[:, k].argmax() for k in cols]
            sco[j] += len(rows) == len(cols) == K and len(set(tm)) == len(tm) and len(set(cm)) == len(cm)
    ab = AWS[int(np.argmax(sco + 1e-3 * (np.array(AWS) == 0.5)))]; lab = (LL[:, mu] + ab * np.log(w)).argmax(1)
    sys.stderr.write(f"boot aw={ab} sco={sco}\n")
with open(OUT, 'w') as fo:
    fo.write('mutation_id\tsample_id\tcluster_id\n')
    for i, x in enumerate(R): fo.write(f"{x['mutation_id']}\tS1\t{lab[i]}\n")
sys.stderr.write(f"K={Kb} mu={G[mu]} w={np.round(w,3)}\n")
