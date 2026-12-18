"""C2 probe (outer 3): for clone pairs merged by <arm> (majority-cluster rule as diag.py), count same-HP pairs between the
two true clones and their reads by pattern (n11, n10, n01), by relation. Informative reads = n11+n10+n01.
usage: python3 merged_reads.py <set_dir> <seed0> <arm>"""
import sys, csv, collections, statistics
D, S0, A = sys.argv[1], int(sys.argv[2]), sys.argv[3]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
by = collections.defaultdict(list)
for s in range(S0, S0 + 120):
    W = f'{D}/s{s}'
    tt = tsv(f'{W}/in/truth_tree.tsv'); par = {r['clone']: r['parent'] for r in tt}
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    pc = {r['mutation_id']: r['clone_id'] for r in tsv(f'{W}/{A}_map.tsv')}
    cross = collections.Counter((tc[m], pc[m]) for m in tc)
    best = {}
    for (c, p), n in sorted(cross.items()):
        if n > best.get(c, (0, None))[0]: best[c] = (n, p)
    g = collections.defaultdict(list)
    for c, (n, p) in best.items(): g[p].append(c)
    pairs = tsv(f'{W}/in/pairs.tsv')
    def anc(a, b):
        x = par.get(b)
        while x and x != 'root':
            if x == a: return True
            x = par.get(x)
        return False
    for cs in g.values():
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                a, b = cs[i], cs[j]
                rel = 'nested' if anc(a, b) or anc(b, a) else 'disjoint'
                inf = sum(int(r['n11']) + int(r['n10']) + int(r['n01']) for r in pairs if {tc.get(r['mutation_i']), tc.get(r['mutation_j'])} == {a, b})
                np_ = sum(1 for r in pairs if {tc.get(r['mutation_i']), tc.get(r['mutation_j'])} == {a, b})
                by[(rel, (s - S0) // 40 + 3)].append((np_, inf))
for k in sorted(by):
    v = by[k]
    print(f'{k[0]:8s} K={k[1]} merged pairs {len(v):3d} | median SNV pairs {statistics.median(x[0] for x in v):.0f} | median informative reads {statistics.median(x[1] for x in v):.0f} | with >=3 reads {sum(x[1] >= 3 for x in v)}')
