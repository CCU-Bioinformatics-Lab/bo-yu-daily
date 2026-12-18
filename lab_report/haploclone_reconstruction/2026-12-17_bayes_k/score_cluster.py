"""Clustering only (no tree), alt>=2 inputs. Truth = clones with >= 5 phased SNVs left (SNVs of smaller clones excluded from
scoring). Per arm: K right, one-to-one (majority mapping clone -> cluster is a bijection with K right), SNVs on the right cluster.
Arms: now = run.precluster.tsv (zero-truncated), m2 = run_m2.precluster.tsv (--precluster-min-alt 2).
usage: python3 score_cluster.py > summary_cluster.txt"""
import csv, collections
from math import comb
F = '/bip8_disk/boyu114/feature_eval_20261212_data/'
SEEDS = [int(x) for x in "1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77".split()]
def score(s, arm):
    W = f'{F}bayesk_20261217/s{s}'
    tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{F}pairs/s{s}/in/truth.tsv'), delimiter='\t')}
    rows = [r for r in csv.DictReader(open(f'{W}/data_hp.alt2.tsv'), delimiter='\t')]
    ph = [r['mutation_id'] for r in rows if r['snv_hp'] in ('HP1', 'HP2')]
    n = collections.Counter(tc[m] for m in ph); vis = {c for c in n if n[c] >= 5}
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(f'{W}/{arm}.precluster.tsv'), delimiter='\t')}
    ids = [r['mutation_id'] for r in rows if tc[r['mutation_id']] in vis]
    tab = collections.Counter((tc[m], cl[m]) for m in ids)
    k = len(set(cl.values())); maj = {c: max((v, q) for (cc, q), v in tab.items() if cc == c)[1] for c in vis}
    o2o = k == len(vis) and len(set(maj.values())) == len(vis)
    ok = sum(tab[(c, maj[c])] for c in vis) if o2o else sum(max(v for (cc, q), v in tab.items() if q == qq) for qq in set(cl[m] for m in ids))
    return k, len(vis), o2o, ok / len(ids)
res = {s: {a: score(s, a) for a in ('run', 'run_m2')} for s in SEEDS}
for a, name in (('run', 'now (zero-truncated)'), ('run_m2', 'min-alt 2 (truncated at 2)')):
    kr = sum(r[a][0] == r[a][1] for r in res.values()); un = sum(r[a][0] < r[a][1] for r in res.values()); ov = sum(r[a][0] > r[a][1] for r in res.values())
    oo = sum(r[a][2] for r in res.values()); acc = sum(r[a][3] for r in res.values()) / len(res)
    print(f'{name:28s} K right {kr:2d} | under {un:2d} | over {ov:2d} | one-to-one {oo:2d} | SNVs right (mean) {acc:.1%}')
def mc(f):
    b = [s for s in res if f(res[s]['run_m2']) and not f(res[s]['run'])]; c = [s for s in res if f(res[s]['run']) and not f(res[s]['run_m2'])]
    m = len(b) + len(c); p = min(1, 2 * sum(comb(m, i) for i in range(min(len(b), len(c)) + 1)) / 2 ** m) if m else 1
    return f'{len(b)}:{len(c)} p {p:.3g} {sorted(b)} / {sorted(c)}'
print('min-alt 2 vs now, K right:', mc(lambda r: r[0] == r[1])); print('min-alt 2 vs now, one-to-one:', mc(lambda r: r[2]))
print('--- per tree where an arm is not one-to-one: seed truthK | now K o2o acc | m2 K o2o acc')
for s in sorted(res):
    a, b = res[s]['run'], res[s]['run_m2']
    if not (a[2] and b[2]): print(f's{s}\t{a[1]} | {a[0]} {int(a[2])} {a[3]:.2f} | {b[0]} {int(b[2])} {b[3]:.2f}')
