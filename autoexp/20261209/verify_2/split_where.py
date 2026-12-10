"""For over-split trees: which true clone (by true CCF) is split across >1 predicted clusters (>=10% of its SNVs each)."""
import csv, sys, collections
run, data, s0, s1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
split_ccf = []; n_over = 0
for s in range(s0, s1 + 1):
    tr = {t['mutation_id']: (t['clone'], float(t['true_ccf'])) for t in csv.DictReader(open(f'{data}/in{s}/truth.tsv'), delimiter='\t')}
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(f'{run}/clusters_s{s}.tsv'), delimiter='\t')}
    tab = collections.defaultdict(collections.Counter)
    for m, (c, f) in tr.items(): tab[(c, f)][cl[m]] += 1
    kt = len(tab); kp = len(set(cl.values()))
    if kp <= kt: continue
    n_over += 1
    out = []
    for (c, f), cnt in sorted(tab.items(), key=lambda x: -x[0][1]):
        tot = sum(cnt.values()); big = [k for k, v in cnt.items() if v >= max(3, .1 * tot)]
        if len(big) > 1: out.append(f'{f:.2f}(n={tot})'); split_ccf.append(f)
    print(s, f'kpred {kp} ktrue {kt}', 'split:', ' '.join(out) or '-', '| true CCFs', ' '.join(f'{f:.2f}' for _, f in sorted(tab, key=lambda x: -x[1])))
lo = sum(f < .5 for f in split_ccf); hi = sum(f >= .5 for f in split_ccf)
print(f'over-split trees {n_over}; split clones CCF<0.5: {lo}, CCF>=0.5: {hi}')
