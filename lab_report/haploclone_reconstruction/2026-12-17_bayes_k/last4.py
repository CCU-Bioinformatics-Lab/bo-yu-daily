"""The 4 trees of the fixed 50 that still lose a clone (4, 24, 28, 30). For each: what the alt>=2 filter removed, the same-HP read pairs
between the two merged clones (raw input; hi-only = parent SNV without child SNV = the only proof of two clones), and the power of the
VAF test (true 3-cluster model vs best 2 clusters, 95% bootstrap null, full binomial without alt filter) when depth is multiplied.
usage: for each seed and depth multiple: OMP_NUM_THREADS=1 python3 last4.py <seed> <mult>; all runs sorted into last4.txt"""
import csv, collections, sys
import numpy as np, bayes_k as bk
D = '/bip8_disk/boyu114/feature_eval_20261212_data/'
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for s in (int(sys.argv[1]),):
    I = D + f'pairs/s{s}/in/'; rows = tsv(I + 'data_hp.tsv'); keep = {r['mutation_id'] for r in tsv(D + f'bayesk_20261217/s{s}/data_hp.alt2.tsv')}
    tc = {r['mutation_id']: r['clone'] for r in tsv(I + 'truth.tsv')}; tr = {r['clone']: float(r['true_ccf']) for r in tsv(I + 'truth_tree.tsv')}
    o = sorted(tr, key=lambda c: -tr[c]); hi, lo = o[1], o[2]
    a, n, lab = [], [], []
    for r in rows:
        h = r['snv_hp']
        if h in ('HP1', 'HP2'):
            x = int(r['alt_' + h.lower()]); a.append(x); n.append(x + int(r['ref_' + h.lower()])); lab.append(tc[r['mutation_id']])
    n = np.array(n, float); cnt = collections.Counter(tc.values()); kc = collections.Counter(tc[m] for m in keep); ph = collections.Counter(lab)
    print(f's{s}: ' + ' / '.join(f'{c} ccf {tr[c]:.3f} SNV {cnt[c]} phased {ph[c]} after alt>=2 {kc[c]}' for c in o), '| own-HP depth', n.mean().round(1))
    np_, b, h_, l_, kp, kh = 0, 0, 0, 0, 0, 0
    for r in tsv(I + 'pairs.tsv'):
        i, j = r['mutation_i'], r['mutation_j']
        if {tc[i], tc[j]} != {hi, lo}: continue
        x, p, q = int(r['n11']), int(r['n10']), int(r['n01'])
        if tc[i] == lo: p, q = q, p
        np_ += 1; b += x; h_ += p; l_ += q
        if i in keep and j in keep: kp += 1; kh += p
    print(f'   cross pairs raw {np_} (both {b}, hi-only {h_}, lo-only {l_}) | after filter {kp} pairs, hi-only {kh} | expected hi-only share {1 - tr[lo] / tr[hi]:.2f}')
    w = np.array([ph[c] for c in o], float); w /= w.sum(); rate = np.array([tr[c] for c in o])
    for m in (int(sys.argv[2]),):
        rng = np.random.default_rng(s * 100 + m); N = n * m; N = N[N > 0]; ft = (rate, w, 0.0)
        alt = bk.lr_stats(N, ft, 2, rng, 60)
        z = rng.choice(3, len(N), p=w); A = rng.binomial(N.astype(int), rate[z]).astype(float); k = A > 0
        f2 = bk.fit(A[k], N[k], 2, bk.fit(A[k], N[k], 1)[:2])
        null = bk.lr_stats(N, f2, 2, rng, 60); q = np.quantile(null, .95)
        print(f'   s{s} depth x{m} ({40 * m}x): median LR {np.median(alt):.1f}, threshold {q:.1f}, power {np.mean(np.array(alt) > q):.2f}', flush=True)
