"""For under-split trees: which true clones (by CCF) share a predicted cluster (majority cluster identical)."""
import csv, sys, collections
run, data, s0, s1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
pairs = []
for s in range(s0, s1 + 1):
    tr = {t['mutation_id']: (t['clone'], float(t['true_ccf'])) for t in csv.DictReader(open(f'{data}/in{s}/truth.tsv'), delimiter='\t')}
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(f'{run}/clusters_s{s}.tsv'), delimiter='\t')}
    tab = collections.defaultdict(collections.Counter)
    for m, (c, f) in tr.items(): tab[(c, f)][cl[m]] += 1
    if len(set(cl.values())) >= len(tab): continue
    maj = collections.defaultdict(list)
    for (c, f), cnt in tab.items(): maj[cnt.most_common(1)[0][0]].append((f, sum(cnt.values())))
    mg = [sorted(v, reverse=True) for v in maj.values() if len(v) > 1]
    print(s, ' ; '.join('+'.join(f'{f:.2f}(n={n})' for f, n in g) for g in mg))
    for g in mg: pairs.append(g[0][0])
print(f'merged groups {len(pairs)}; top CCF of group >=0.99 (trunk absorbs): {sum(p >= .99 for p in pairs)}')
