"""Surprise 4: per tree, map each pre-cluster to the true clone holding most of its SNVs. over = some true clone is the
majority of >= 2 clusters; under = some cluster holds >= 20% of its SNVs from a second true clone (merged clones).
2x2 (over yes/no x under yes/no) per cfg and N. usage: split2x2.py cfg [cfg...]"""
import csv, sys, collections
D = '/bip8_disk/boyu114/autoexp_20261210b_data/abl'
for c in sys.argv[1:]:
    tab = collections.defaultdict(collections.Counter)
    for r in csv.DictReader(open(f'{D}/{c}/score.tsv'), delimiter='\t'):
        if r['k_pre'] == 'NA': continue
        s = r['seed']; W = f'{D}/{c}'
        tc = {x['mutation_id']: x['clone'] for x in csv.DictReader(open(f'{W}/in/in{s}/truth.tsv'), delimiter='\t')}
        cl = {x['mutation_id']: x['cluster_id'] for x in csv.DictReader(open(f'{W}/clusters/clusters_s{s}.tsv'), delimiter='\t')}
        comp = collections.defaultdict(collections.Counter)
        for m, k in cl.items(): comp[k][tc[m]] += 1
        maj = collections.Counter(v.most_common(1)[0][0] for v in comp.values())
        over = any(n >= 2 for n in maj.values())
        under = any(len(v) > 1 and v.most_common(2)[1][1] >= 0.2 * sum(v.values()) for v in comp.values())
        tab[r['cell'][:2]][(over, under)] += 1
    for n, t in sorted(tab.items()):
        print(c, n, 'neither', t[(False, False)], 'over only', t[(True, False)], 'under only', t[(False, True)], 'both', t[(True, True)])
