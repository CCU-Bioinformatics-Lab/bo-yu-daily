"""Exploration: can within-cluster discordance be explained by a misassigned SNV?
For every discordant within-cluster pair (i, j) after HP clustering (alt>=2, min-alt 2): for each of i, j, the own-HP binomial
log-likelihood cost of moving it to its best OTHER existing cluster (cluster rate = mean own-HP VAF of its SNVs).
cost = ll(current) - ll(best other); small cost = plausibly misassigned. Print per cluster: min over discordant pairs of
min(cost_i, cost_j), label (mixed = cluster truly holds >= 2 visible clones).
usage: python3 discord_explain.py > discord_explain.txt"""
import csv, collections, math
F = '/bip8_disk/boyu114/feature_eval_20261212_data/'
SEEDS = [int(x) for x in "1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77".split()]
def lb(a, d, p):
    p = min(max(p, 1e-4), 1 - 1e-4); return a * math.log(p) + (d - a) * math.log(1 - p)
print('seed\tcluster\tlabel\tn_discordant_pairs\tmax_over_pairs(min_cost_i_j)\tcosts')
for s in SEEDS:
    I, W = f'{F}pairs/s{s}/in', f'{F}bayesk_20261217/s{s}'
    tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{I}/truth.tsv'), delimiter='\t')}
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(f'{W}/run_m2.precluster.tsv'), delimiter='\t')}
    obs = {}
    for r in csv.DictReader(open(f'{W}/data_hp.alt2.tsv'), delimiter='\t'):
        h = r['snv_hp']
        if h in ('HP1', 'HP2'):
            a = int(r['alt_' + h.lower()]); obs[r['mutation_id']] = (a, a + int(r['ref_' + h.lower()]))
    keep = set(obs)
    rate = {}
    for q in set(cl[m] for m in keep):
        A = sum(obs[m][0] for m in keep if cl[m] == q); D = sum(obs[m][1] for m in keep if cl[m] == q); rate[q] = A / D
    n = collections.Counter(tc[m] for m in keep); vis = {c for c in n if n[c] >= 5}
    maj = {c: collections.Counter(cl[m] for m in keep if tc[m] == c).most_common(1)[0][0] for c in vis}
    def cost(m):
        a, d = obs[m]; q = cl[m]
        others = [lb(a, d, rate[x]) for x in rate if x != q]
        return lb(a, d, rate[q]) - max(others) if others else float('inf')
    per = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{I}/pairs.tsv'), delimiter='\t'):
        i, j = r['mutation_i'], r['mutation_j']
        if i in keep and j in keep and cl[i] == cl[j] and int(r['n10']) + int(r['n01']) > 0:
            per[cl[i]].append(min(cost(i), cost(j)))
    for q, cs in sorted(per.items()):
        lab = 'mixed' if sum(maj[c] == q for c in vis) >= 2 else 'pure'
        print(f's{s}\t{q}\t{lab}\t{len(cs)}\t{max(cs):.1f}\t{",".join(f"{c:.1f}" for c in sorted(cs))}')
