"""Frozen rule (2026-12-17, before the fresh trees): after HP clustering, a cluster gets one extra clone when it holds a
within-cluster read pair with a discordant read (n10 + n01 > 0) that cannot be explained by moving either SNV to another
existing cluster: min(cost_i, cost_j) > COST, cost = own-HP binomial log-likelihood of the SNV in its cluster minus its best
other cluster (cluster rate = pooled own-HP VAF). COST = 10, set from the exploration set (pure <= 5.0, mixed >= 86.9) and not tuned
afterwards. Clustering only: K_new = K_HP + number of such clusters.
usage: python3 pair_rule.py <in_dir with pairs.tsv> <data_hp.alt2.tsv> <precluster.tsv>  -> prints K_HP K_new"""
import sys, csv, math
COST = 10.0
I, path, pre = sys.argv[1:4]
def lb(a, d, p):
    p = min(max(p, 1e-4), 1 - 1e-4); return a * math.log(p) + (d - a) * math.log(1 - p)
cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(pre), delimiter='\t')}
obs = {}
for r in csv.DictReader(open(path), delimiter='\t'):
    h = r['snv_hp']
    if h in ('HP1', 'HP2'):
        a = int(r['alt_' + h.lower()]); obs[r['mutation_id']] = (a, a + int(r['ref_' + h.lower()]))
rate = {}
for q in set(cl[m] for m in obs):
    rate[q] = sum(obs[m][0] for m in obs if cl[m] == q) / sum(obs[m][1] for m in obs if cl[m] == q)
def cost(m):
    a, d = obs[m]; o = [lb(a, d, rate[x]) for x in rate if x != cl[m]]
    return lb(a, d, rate[cl[m]]) - max(o) if o else float('inf')
flag = set()
for r in csv.DictReader(open(f'{I}/pairs.tsv'), delimiter='\t'):
    i, j = r['mutation_i'], r['mutation_j']
    if i in obs and j in obs and cl[i] == cl[j] and int(r['n10']) + int(r['n01']) > 0 and min(cost(i), cost(j)) > COST:
        flag.add(cl[i])
k = len(set(cl.values())); print(k, k + len(flag))
