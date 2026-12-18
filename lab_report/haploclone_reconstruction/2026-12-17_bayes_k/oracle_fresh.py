"""After the alt>=2 filter: truth K (clones with >= MIN phased SNVs left), haploclone's K, and the oracle K.
Oracle = Bayes rule (bayes_k.py) between the best (K_true - 1)-cluster fit and the TRUE K_true-cluster model (EM-refined from the
true CCFs and the post-filter sizes). SNVs of clones below MIN are kept in the data (they are real calls) but do not count as a cluster.
Copy of oracle_filt.py for the fresh trees (fresh.sh); only the truth path differs.
usage: python3 oracle_fresh.py <seed> <data_hp.alt2.tsv> <run.precluster.tsv> [B]   -> one TSV line"""
import sys, csv, collections
import numpy as np
import bayes_k as bk

MIN = 5
s, path, pre = int(sys.argv[1]), sys.argv[2], sys.argv[3]; B = int(sys.argv[4]) if len(sys.argv) > 4 else 60
I = f'/bip8_disk/boyu114/feature_eval_20261212_data/bayesk_20261217/fresh/s{s}/in'
tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{I}/truth.tsv'), delimiter='\t')}
tr = {r['clone']: float(r['true_ccf']) for r in csv.DictReader(open(f'{I}/truth_tree.tsv'), delimiter='\t')}
a, n, lab = [], [], []
for r in csv.DictReader(open(path), delimiter='\t'):
    h = r['snv_hp']
    if h in ('HP1', 'HP2'):
        x, rf = int(r['alt_' + h.lower()]), int(r['ref_' + h.lower()])
        if x + rf: a.append(x); n.append(x + rf); lab.append(tc[r['mutation_id']])
a, n = np.array(a, float), np.array(n, float)
cnt = collections.Counter(lab)
vis = sorted([c for c in tr if cnt[c] >= MIN], key=lambda c: -tr[c]); kt = len(vis)
kc = len({x['cluster_id'] for x in csv.DictReader(open(pre), delimiter='\t')})
rng = np.random.default_rng(2000 + s)
# truth model: visible clones; SNVs of invisible clones go to the nearest visible clone by CCF (their weight is merged there)
w = collections.Counter()
for c in tr:
    if cnt[c]: w[min(vis, key=lambda v: abs(tr[v] - tr[c]))] += cnt[c]
tw = np.array([w[c] for c in vis], float); tw /= tw.sum()
ft = bk.em(a, n, [tr[c] for c in vis], tw)
fk = bk.fit(a, n, 1)
for K in range(2, kt):
    fk = bk.fit(a, n, K, (fk[0], fk[1]))
lr = 2 * (ft[2] - fk[2])
null = bk.lr_stats(n, fk, kt - 1, rng, B); alt = bk.lr_stats(n, ft, kt - 1, rng, B)
ko = kt if bk.bayes_rule(lr, null, alt) else kt - 1
sizes = '/'.join(f'{c}:{tr[c]:.3f}:{cnt[c]}' for c in sorted(tr, key=lambda c: -tr[c]))
print(f'{s}\t{kt}\t{kc}\t{ko}\t{lr:.1f}\t{len(a)}\t{sizes}', flush=True)
