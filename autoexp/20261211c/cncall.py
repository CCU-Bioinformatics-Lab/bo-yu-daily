#!/usr/bin/env python3
"""M1 (autoexp 20261211c): simulated allele-specific subclonal CN caller, short-read (SR) vs long-read (LR) mode.

For every CN segment (= distinct true state tuple seg_a1 seg_a2 seg_b1 seg_b2 seg_phi in convert4.py output) we simulate
germline heterozygous sites and depth bins from the TRUE state, then re-estimate the state by maximum likelihood over
integer states (two states a, b + fraction phi, like Battenberg / Wakhan) and write the ESTIMATE back into seg_* columns.

Observation model (identical in both modes; only phasing differs):
- segment length L Mb (fixed per run), het density 1 per HETKB kb -> n_het sites; depth bins of 100 kb.
- tumour copies c = t*(A(1-phi)+B phi) + 2(1-t); hap1 fraction f1 = (t*(a1(1-phi)+b1 phi) + (1-t)) / c.
- bin log-depth ratio = log(c / cbar) + N(0, BINSD)    (cbar = SNV-weighted mean c over the tumour; purity, ploidy known)
- het depth d ~ Poisson(COV/2 * c/cbar);  hap1 reads x ~ BetaBinomial(d, f1, RHO)
- LR: hets are phased (orientation known and consistent with the SNV HP labels: same reads, same phase blocks)
       -> L(f1) = sum log BB(x; d, f1)
- SR: unphased -> L(f1) = sum log(0.5 BB(x; d, f1) + 0.5 BB(x; d, 1 - f1)); the reported hap orientation of the
       segment is random (coin flip), i.e. unrelated to SNV HP labels.
Prior: log p = -PEN * (#alleles changed between a and b, 0 if phi = 0) -- favour clonal / simplest; same in both modes.
Search: a1, a2 in 0..AMAX, b differs from a by <= 2 per allele, phi grid 0.02..0.98 step 0.02 (+ clonal).

usage: cncall.py IN_data_hp.tsv OUT_data_hp.tsv MODE(SR|LR|TRUE) COV L_MB SEED [SEGLOG]
env: HETKB=1.5 BINSD=0.15 RHO=0.01 PEN=4 AMAX=5"""
import csv, sys, os, math, zlib, collections
import numpy as np
from scipy.special import gammaln

src, out, mode, cov, Lmb, seed = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
seglog = sys.argv[7] if len(sys.argv) > 7 else None
HETKB = float(os.environ.get('HETKB', 1.5)); BINSD = float(os.environ.get('BINSD', 0.15))
RHO = float(os.environ.get('RHO', 0.01)); PEN = float(os.environ.get('PEN', 4)); AMAX = int(os.environ.get('AMAX', 5))
rows = list(csv.DictReader(open(src), delimiter='\t'))
key = lambda r: (int(r['seg_a1']), int(r['seg_a2']), int(r['seg_b1']), int(r['seg_b2']), float(r['seg_phi']))
t = float(rows[0]['tumour_content'])
cnt = collections.Counter(key(r) for r in rows)
ccopy = lambda a1, a2, b1, b2, ph: t * ((a1 + a2) * (1 - ph) + (b1 + b2) * ph) + 2 * (1 - t)
cbar = sum(n * ccopy(*k) for k, n in cnt.items()) / sum(cnt.values())

F = np.linspace(0.0005, 0.9995, 1999)   # f1 grid
PH = np.round(np.arange(0.02, 0.981, 0.02), 4)
# candidate list: (a1, a2, b1, b2, phi, prior)
cand = []
for a1 in range(AMAX + 1):
    for a2 in range(AMAX + 1):
        if a1 + a2 == 0: continue
        cand.append((a1, a2, a1, a2, 0.0, 0.0))
        for b1 in range(max(0, a1 - 2), min(AMAX, a1 + 2) + 1):
            for b2 in range(max(0, a2 - 2), min(AMAX, a2 + 2) + 1):
                if (b1, b2) == (a1, a2) or b1 + b2 == 0: continue
                ch = abs(b1 - a1) + abs(b2 - a2)
                for ph in PH: cand.append((a1, a2, b1, b2, float(ph), -PEN * ch))
C = np.array(cand)
Cc = t * ((C[:, 0] + C[:, 1]) * (1 - C[:, 4]) + (C[:, 2] + C[:, 3]) * C[:, 4]) + 2 * (1 - t)
Cf = (t * (C[:, 0] * (1 - C[:, 4]) + C[:, 2] * C[:, 4]) + (1 - t)) / Cc
fidx = np.clip(np.searchsorted(F, Cf), 0, len(F) - 1)

def lbb(x, d, p, rho):   # beta-binomial log pmf without the binomial coefficient (constant in p), vectorised over p
    s = (1 - rho) / rho; al = p * s; be = (1 - p) * s
    return gammaln(x + al) + gammaln(d - x + be) - gammaln(d + s) - gammaln(al) - gammaln(be) + gammaln(s)

est, segrows = {}, []
for k in sorted(cnt):
    rng = np.random.default_rng([seed, zlib.crc32(repr(k).encode())])
    c = ccopy(*k); f1 = (t * (k[0] * (1 - k[4]) + k[2] * k[4]) + (1 - t)) / c
    nb = max(1, int(round(Lmb * 10))); nh = max(1, int(round(Lmb * 1000 / HETKB)))
    ld = math.log(c / cbar) + rng.normal(0, BINSD, nb).mean()
    if mode == 'TRUE':
        est[k] = k; continue
    d = rng.poisson(cov / 2 * c / cbar, nh); keep = d > 0; d = d[keep]
    p = rng.beta(f1 * (1 - RHO) / RHO, (1 - f1) * (1 - RHO) / RHO, len(d)); x = rng.binomial(d, p)
    # allele log-likelihood over the f1 grid; aggregate identical (d, x) to save time
    dx, w = np.unique(np.stack([d, x], 1), axis=0, return_counts=True)
    LA = np.zeros(len(F))
    for j in range(0, len(F), 200):
        f = F[None, j:j + 200]
        A = lbb(dx[:, 1:2], dx[:, 0:1], f, RHO)
        if mode == 'SR':
            B = lbb(dx[:, 1:2], dx[:, 0:1], 1 - f, RHO); A = np.logaddexp(A, B) - math.log(2)
        LA[j:j + 200] = (A * w[:, None]).sum(0)
    LD = -0.5 * ((ld - np.log(Cc / cbar)) / (BINSD / math.sqrt(nb))) ** 2
    tot = LD + LA[fidx] + C[:, 5]
    b = C[tot.argmax()]
    e = (int(b[0]), int(b[1]), int(b[2]), int(b[3]), round(float(b[4]), 4))
    if e[4] > 0.5: e = (e[2], e[3], e[0], e[1], round(1 - e[4], 4))   # a = majority state, as convert4.py
    if e[4] == 0: e = (e[0], e[1], e[0], e[1], 0.0)
    if mode == 'SR' and rng.random() < 0.5: e = (e[1], e[0], e[3], e[2], e[4])   # orientation unknown
    est[k] = e
    segrows.append((k, e, cnt[k]))

for r in rows:
    e = est[key(r)]
    r.update(seg_a1=e[0], seg_a2=e[1], seg_b1=e[2], seg_b2=e[3], seg_phi=e[4])
with open(out, 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(rows)
if seglog:
    with open(seglog, 'w') as f:
        f.write('true\test\tn_snv\tstate_ok\tstate_ok_unoriented\tphi_err\n')
        def same(k, e):   # same two states with same shares (a/b labels may swap), phi within 0.05
            S = lambda z: sorted([((z[0], z[1]), 1 - z[4]), ((z[2], z[3]), z[4])]) if z[4] > 0 else [((z[0], z[1]), 1.0)]
            P, Q = S(k), S(e)
            return len(P) == len(Q) and all(p[0] == q[0] and abs(p[1] - q[1]) < 0.05 for p, q in zip(P, Q))
        for k, e, n in segrows:
            sw = (k[1], k[0], k[3], k[2], k[4])
            f.write(f'{k}\t{e}\t{n}\t{int(same(k, e))}\t{int(same(k, e) or same(sw, e))}\t{abs(k[4] - e[4]):.3f}\n')
