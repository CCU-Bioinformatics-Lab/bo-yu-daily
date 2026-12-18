"""Category-3 trees (25, 34, 60): is the small clone missed because the K test is strict, or because the K=3 fit does not find it?
Binomial mixture log-likelihood on own-HP counts: (a) K=2 fit (haploclone default), (b) K=3 with the TRUE rates and weights
(re-estimated by EM started at the truth), (c) haploclone's K=3 fit at alpha 0.20 (s25 only reached K=3). usage: python3 ktest_oracle.py"""
import csv, math, collections
F = '/bip8_disk/boyu114/feature_eval_20261212_data/'
def lbin(a, n, p):
    p = min(max(p, 1e-6), 1 - 1e-6); return math.lgamma(n + 1) - math.lgamma(a + 1) - math.lgamma(n - a + 1) + a * math.log(p) + (n - a) * math.log(1 - p)
def ll(obs, rates, w):
    return sum(math.log(sum(wk * math.exp(lbin(a, n, r)) for r, wk in zip(rates, w))) for a, n in obs)
def em(obs, rates, w, it=300):
    for _ in range(it):
        R = []
        for a, n in obs:
            q = [wk * math.exp(lbin(a, n, r)) for r, wk in zip(rates, w)]; z = sum(q); R.append([x / z for x in q])
        w = [sum(r[k] for r in R) / len(obs) for k in range(len(rates))]
        rates = [sum(r[k] * a for r, (a, n) in zip(R, obs)) / max(1e-12, sum(r[k] * n for r, (a, n) in zip(R, obs))) for k in range(len(rates))]
    return rates, w
for s in (25, 34, 60):
    I = f'{F}pairs/s{s}/in'
    tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{I}/truth.tsv'), delimiter='\t')}
    tr = {r['clone']: float(r['true_ccf']) for r in csv.DictReader(open(f'{I}/truth_tree.tsv'), delimiter='\t')}
    obs, lab = [], []
    for r in csv.DictReader(open(f'{I}/data_hp.tsv'), delimiter='\t'):
        h = r['snv_hp']
        if h in ('HP1', 'HP2'):
            a, rf = int(r['alt_' + h.lower()]), int(r['ref_' + h.lower()])
            if a + rf: obs.append((a, a + rf)); lab.append(tc[r['mutation_id']])
    n = collections.Counter(lab); cl = sorted(tr, key=lambda c: -tr[c])
    r2, w2 = em(obs, [1.0, 0.35], [0.5, 0.5])
    r3, w3 = em(obs, [tr[c] for c in cl], [n[c] / len(obs) for c in cl])
    l2, l3 = ll(obs, r2, w2), ll(obs, r3, w3)
    print(f's{s}: K=2 fit rates {[round(x, 3) for x in r2]} ll {l2:.1f} | K=3 from truth rates {[round(x, 3) for x in r3]} weights {[round(x, 3) for x in w3]} ll {l3:.1f} | 2*gain {2 * (l3 - l2):.1f}')
    if s == 25:
        rh, wh = em(obs, [1.0, 0.345, 0.266], [0.5, 0.43, 0.07])
        print(f'     K=3 from haploclone alpha 0.20 start: rates {[round(x, 3) for x in rh]} ll {ll(obs, rh, wh):.1f}')
