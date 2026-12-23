"""usage: python3 analyse.py <set> [arm without] [arm with]   paired by tree: for each tree the number of draws right (or over-split) with - without the loss evidence; exact two-sided sign-flip test over trees.
Then the evidence each tree held: parent SNVs on the lost HP with >= 1 alt read (truth), against right / not right."""
import collections, itertools, os, sys
from score import table, D, s
S = sys.argv[1]; OA, LA = (sys.argv[2:] + ['l2_oa', 'l2_la'][len(sys.argv) - 2:])[:2]
def flip(d):   # exact distribution of the sum of +-|d|
    d = [abs(x) for x in d if x]; c = collections.Counter({0: 1})
    for x in d: c = collections.Counter({k: sum(v for q, v in ((k - x, c[k - x]), (k + x, c[k + x]))) for k in {q + y for q in c for y in (-x, x)}})
    return c
def test(a, b, key):
    T = collections.defaultdict(list)
    for q in a:
        if a[q] and b.get(q): T[q[0]].append(b[q][key] - a[q][key])
    d = [sum(v) for v in T.values()]; c = flip(d); t = abs(sum(d)); p = sum(v for k, v in c.items() if abs(k) >= t) / sum(c.values())
    return f'{sum(a[q][key] for q in a if a[q] and b.get(q))} -> {sum(b[q][key] for q in a if a[q] and b.get(q))} of {sum(map(len, T.values()))} | trees up {sum(x > 0 for x in d)}, down {sum(x < 0 for x in d)} | p {p:.3g}'
CONDS = {'L30': '0 1', 'M30': '0 1', 'L10': '0', 'P30': '0', 'L30e': '0', 'M30e': '0'} if S == 'test' else {c: '0' for c in ('L30', 'M30', 'L10', 'P30', 'L30e', 'M30e')}
V = {}
for c, r in CONDS.items():
    v = table(S, ['hg8r'], [c], [OA, LA], r.split()); V[c] = v
    for key in ('right', 'tree', 'over', 'under'): print(c, key, test(v['hg8r', c, OA], v['hg8r', c, LA], key), sep='\t')
print()
for c in ('L30', 'L10'):
    by = collections.defaultdict(list)
    for (seed, r), q in V[c]['hg8r', c, LA].items():
        if not q: continue
        W = f'{D}/{S}/hg8r/{c}/s{seed}/r{r}/in'; tc = {x['mutation_id']: x['clone'] for x in s.tsv(W + '/truth.tsv')}; n = 0
        for x in s.tsv(W + '/data_hp.tsv'):
            h = x['snv_hp'][-1]; n += tc[x['mutation_id']] == '2' and h in '12' and .05 < 1 - float(x['cnm_hp' + h]) < .95
        o = V[c]['hg8r', c, OA][seed, r]; by['0' if n == 0 else '1-2' if n < 3 else '3-5' if n < 6 else '>= 6'].append((bool(o and o['right']), q['right']))
    for k in ('0', '1-2', '3-5', '>= 6'):
        if by[k]: print(c, f'parent SNVs seen on the lost HP {k}: draws {len(by[k])}, right without {sum(x for x, _ in by[k])}, with {sum(y for _, y in by[k])}', sep='\t')
