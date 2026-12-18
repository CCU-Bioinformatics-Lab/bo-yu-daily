"""The 9 trees whose HP pre-clustering found too few clusters (20 kb, 5 SNV/Mb, 50 balanced trees; user 2026-12-15:
「剩下的 9 棵在 hp 分群是為甚麼分不好，先分類並個別分析」). Per tree: truth clones (parent, CCF, SNV count), which true clones
share one inferred cluster, the CCF gap, own-HP depth, and the separation in noise units d = gap / per-SNV SD of own-HP VAF.
usage: python3 hp_merged9.py > hp_merged9.txt"""
import csv, collections, math, statistics as st
F = '/bip8_disk/boyu114/feature_eval_20261212_data/'
B = {5, 6, 7, 8, 9, 12, 18, 19, 22, 26, 32, 34, 35, 36, 41, 42, 45, 47, 51, 60, 63, 71, 72, 75, 77}
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for s in (4, 8, 24, 25, 28, 34, 41, 42, 60):
    I = f'{F}pairs/s{s}/in'
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
    tree = {r['clone']: (r['parent'], float(r['true_ccf'])) for r in tsv(f'{I}/truth_tree.tsv')}
    ic = {r['mutation_id']: r['cluster_id'] for r in tsv(f'{F}pairsonly_20261215/pairclust/s{s}/run_mpair.precluster.tsv')}
    obs = {}
    for r in tsv(f'{I}/data_hp.tsv'):
        h = r['snv_hp']
        if h in ('HP1', 'HP2'):
            a, rf = int(r['alt_' + h.lower()]), int(r['ref_' + h.lower()])
            if a + rf: obs[r['mutation_id']] = (a, a + rf)
    n = collections.Counter(tc.values())
    by = collections.defaultdict(collections.Counter)
    for m, c in ic.items(): by[c][tc[m]] += 1
    print(f'== s{s} ({"branching" if s in B else "linear"})  truth: ' + ', '.join(f'{c} (parent {p}, CCF {f:.3f}, {n[c]} SNV)' for c, (p, f) in sorted(tree.items(), key=lambda x: -x[1][1])))
    print('   HP clusters: ' + ' | '.join(f'cl{c}: ' + ' '.join(f'{t}:{k}' for t, k in sorted(x.items())) for c, x in sorted(by.items())))
    for c, x in by.items():
        big = [t for t, k in x.items() if k >= 0.1 * n[t]]
        if len(big) >= 2:
            f = sorted(((tree[t][1], t) for t in big), reverse=True)
            (f1, t1), (f2, t2) = f[0], f[1]
            dep = st.mean(d for m, (a, d) in obs.items() if tc[m] in (t1, t2))
            sd = math.sqrt(((f1 + f2) / 2) * (1 - (f1 + f2) / 2) / dep)
            m1 = [a / d for m, (a, d) in obs.items() if tc[m] == t1]; m2 = [a / d for m, (a, d) in obs.items() if tc[m] == t2]
            print(f'   merged {t1} (CCF {f1:.3f}) + {t2} (CCF {f2:.3f}): gap {f1 - f2:.3f}, relation {"parent-child" if tree[t2][0] == t1 or tree[t1][0] == t2 else "siblings"}, '
                  f'own-HP depth {dep:.1f}, per-SNV SD {sd:.3f}, d = {(f1 - f2) / sd:.2f}; observed mean VAF {st.mean(m1):.3f} / {st.mean(m2):.3f}; SNVs {n[t1]} / {n[t2]}')
