"""Within-cluster read-pair discordance after HP clustering (alt>=2, --precluster-min-alt 2), 50 trees, no noise.
Two SNVs of the same clone on one read are both alt or both ref (n10 = n01 = 0 without errors); a read with one alt and one ref
inside a cluster proves the cluster mixes two clones, whatever the CCF gap. For every cluster: number of within-cluster pairs,
discordant reads (n10 + n01), and whether the cluster truly holds >= 2 visible clones (>= 5 phased SNVs each, by majority).
usage: python3 pair_discord.py > pair_discord.txt"""
import csv, collections
F = '/bip8_disk/boyu114/feature_eval_20261212_data/'
SEEDS = [int(x) for x in "1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77".split()]
print('seed\tcluster\ttrue_clones_in_cluster(majority)\tSNVs\twithin_pairs\tpairs_across_true_clones\tdiscordant_reads\tdiscordant_reads_same_true_clone')
for s in SEEDS:
    I, W = f'{F}pairs/s{s}/in', f'{F}bayesk_20261217/s{s}'
    tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{I}/truth.tsv'), delimiter='\t')}
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(f'{W}/run_m2.precluster.tsv'), delimiter='\t')}
    keep = {r['mutation_id'] for r in csv.DictReader(open(f'{W}/data_hp.alt2.tsv'), delimiter='\t') if r['snv_hp'] in ('HP1', 'HP2')}
    n = collections.Counter(tc[m] for m in keep); vis = {c for c in n if n[c] >= 5}
    maj = {c: collections.Counter(cl[m] for m in keep if tc[m] == c).most_common(1)[0][0] for c in vis}
    st = collections.defaultdict(lambda: [0, 0, 0, 0])
    for r in csv.DictReader(open(f'{I}/pairs.tsv'), delimiter='\t'):
        i, j = r['mutation_i'], r['mutation_j']
        if i not in keep or j not in keep or cl[i] != cl[j]: continue
        q = cl[i]; d = int(r['n10']) + int(r['n01'])
        st[q][0] += 1; st[q][1] += tc[i] != tc[j]; st[q][2] += d; st[q][3] += d if tc[i] == tc[j] else 0
    for q in sorted(set(cl[m] for m in keep)):
        clones = sorted(c for c in vis if maj[c] == q)
        size = sum(1 for m in keep if cl[m] == q)
        print(f's{s}\t{q}\t{",".join(clones)}\t{size}\t' + '\t'.join(map(str, st[q])))
