"""Clone count right per arm over the 5 read draws (same reads for counts and pairs, no read errors). K accepted = clones with >= 5 seen SNVs, or clones
with any seen SNV (same rule as autoexp/20261218/score). Joint model: level 1% on the gamma-tail p, frozen. usage: python3 score.py"""
import csv, glob, collections
D = '/bip8_disk/boyu114/autoexp_20261218_data/sets/'; Q = [f'q{i}' for i in range(5)]
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t')); NINE = [24, 28, 4, 42, 10, 39, 25, 34, 60]
def kj(p, a=.01):
    k = 1
    for l in open(p):
        f = l.split('\t')
        if float(f[3]) > a: break
        k = int(f[0]) + 1
    return k
R = collections.defaultdict(dict); ev = {}
for q in Q:
    for W in glob.glob(D + q + '/s*'):
        s = int(W.split('/s')[-1]); T = {r['mutation_id']: r['clone'] for r in rd(W + '/in/truth.tsv')}
        n = collections.Counter(T[r['mutation_id']] for r in rd(W + '/work/a1.tsv')); ok = {sum(v >= 5 for v in n.values()), len(n)}
        for a, f in (('hp', lambda: int(open(W + '/k_hp1.txt').read())), ('rule', lambda: int(open(W + '/k_hpr1.txt').read())), ('joint', lambda: kj(W + '/kpath_joint.tsv')), ('joint_nopair', lambda: kj(W + '/kpath_joint_nopair.tsv'))):
            try: k = f()
            except (FileNotFoundError, ValueError): continue
            R[a][q, s] = (k, k in ok, k < min(ok), k > max(ok))
for a in R:
    print(a, 'right', [f"{sum(v[1] for (q, s), v in R[a].items() if q == x)}/{sum(q == x for q, s in R[a])}" for x in Q], 'under', sum(v[2] for v in R[a].values()), 'over', sum(v[3] for v in R[a].values()))
print('\nnine trees: times right of the draws done'); print('tree', *R, sep='\t')
for s in NINE: print(s, *(f"{sum(R[a][q, s][1] for q in Q if (q, s) in R[a])}/{sum((q, s) in R[a] for q in Q)}" for a in R), sep='\t')
print('\nother trees with any miss')
for s in sorted({s for a in R for _, s in R[a]} - set(NINE)):
    m = {a: [f'{q}:{R[a][q, s][0]}' for q in Q if (q, s) in R[a] and not R[a][q, s][1]] for a in R}
    if any(m.values()): print(s, {a: v for a, v in m.items() if v})
