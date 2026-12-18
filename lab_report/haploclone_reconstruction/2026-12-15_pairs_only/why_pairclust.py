"""Why pair-refined clustering (--precluster-pairs) broke trees (2026-12-15). Per tree: truth clone CCFs, HP clustering vs pair-refined
clustering (confusion vs truth), SNVs moved right/wrong, and pair coverage: SNVs with >=1 pair, pairs between each two true clones.
usage: python3 why_pairclust.py > why_pairclust.txt"""
import csv, collections
D = '/bip8_disk/boyu114/feature_eval_20261212_data'; P = f'{D}/pairsonly_20261215/pairclust'
def tsv(f): return list(csv.DictReader(open(f), delimiter='\t'))
def clus(f): return {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
def show(s):
    I = f'{D}/pairs/s{s}/in'
    t = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
    tree = {r['clone']: (r['parent'], float(r['true_ccf'])) for r in tsv(f'{I}/truth_tree.tsv')}
    a = clus(f'{P}/s{s}/run_ppc.precluster.tsv'); b = clus(f'{P}/s{s}/run_ppc.precluster_pairs.tsv')
    def best(c):  # majority truth clone of each cluster
        m = collections.defaultdict(collections.Counter)
        for k, v in c.items(): m[v][t[k]] += 1
        return {v: x.most_common(1)[0][0] for v, x in m.items()}, m
    ba, ma = best(a); bb, mb = best(b)
    ra = sum(ba[a[k]] == t[k] for k in t); rb = sum(bb[b[k]] == t[k] for k in t)
    mv = [k for k in t if a[k] != b[k]]
    mvr = sum(bb[b[k]] == t[k] and ba[a[k]] != t[k] for k in mv); mvw = sum(bb[b[k]] != t[k] and ba[a[k]] == t[k] for k in mv)
    pr = tsv(f'{I}/pairs.tsv'); has = collections.Counter(); bt = collections.Counter(); inf = collections.Counter()
    for r in pr:
        i, j = r['mutation_i'], r['mutation_j']; has[i] += 1; has[j] += 1
        key = tuple(sorted((t[i], t[j]))); bt[key] += 1
        if int(r['n10']) + int(r['n01']) > 0: inf[key] += 1
    print(f'== s{s}  truth: ' + ', '.join(f'clone {c} (parent {p}, CCF {f:.2f}, {sum(v == c for v in t.values())} SNV)' for c, (p, f) in tree.items()))
    print(f'   SNVs with >=1 pair: {sum(1 for k in t if has[k])}/{len(t)}; median pairs per SNV {sorted(has[k] for k in t)[len(t)//2]}')
    print('   pairs between true clones (all / with a discordant read):', ', '.join(f'{x}-{y} {bt[(x, y)]}/{inf[(x, y)]}' for x, y in sorted(bt)))
    for nm, m in (('HP clustering', ma), ('pair refined ', mb)):
        print(f'   {nm}:', ' | '.join(f'cl {v}: ' + ' '.join(f'c{c}:{n}' for c, n in sorted(x.items())) for v, x in sorted(m.items())))
    print(f'   SNVs in majority-correct cluster: HP {ra} -> pair {rb}; moved {len(mv)} (to right {mvr}, to wrong {mvw})')
for grp, S in (('broken by pair clustering', [3, 11, 16, 38, 22, 63]), ('fixed by pair clustering', [26, 35, 45]), ('clusters merged, examples', [24, 1, 41])):
    print(f'######## {grp}'); [show(s) for s in S]
