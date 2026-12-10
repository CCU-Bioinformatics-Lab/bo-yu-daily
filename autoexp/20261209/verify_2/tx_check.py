"""Independent recompute of TRACERx real vs diplosim depth (n=5 and 9-15 strata); trunk derived from edges (root with no parent)."""
import csv, glob, os, collections, numpy as np
TX = '/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002/'
def shape(edges, trunk=None):
    kids = collections.defaultdict(list); par = {}
    nodes = set()
    for p, c in edges:
        nodes |= {p, c}
        if p != c: kids[p].append(c); par[c] = p
    roots = [v for v in nodes if v not in par]
    assert len(roots) == 1, roots
    r = roots[0]
    if trunk is not None: assert str(r) == str(trunk), (r, trunk)
    dep = {r: 0}; st = [r]
    while st:
        v = st.pop()
        for c in kids[v]: dep[c] = dep[v] + 1; st.append(c)
    assert len(dep) == len(nodes)
    return len(nodes), max(dep.values()), max((len(k) for k in kids.values()), default=0)
meta = {r['tumour_id']: r for r in csv.DictReader(open(TX + 'derived_tsv/tree_meta.tsv'), delimiter='\t')}
E = collections.defaultdict(list)
for r in csv.DictReader(open(TX + 'derived_tsv/tree_edges.tsv'), delimiter='\t'): E[r['tumour_id']].append((r['parent'], r['child']))
real = {t: shape(e, meta[t]['trunk']) for t, e in E.items()}
print('real tumours', len(real), 'n=1 (self-loop)', sum(v[0] == 1 for v in real.values()))
sim = collections.defaultdict(list)
for f in glob.glob('autoexp/20261209/tracerx_depth/work/trees/n*_s*.tsv'):
    rows = list(csv.DictReader(open(f), delimiter='\t'))
    root = [r for r in rows if r['Truncal'] == 'Yes']; assert len(root) == 1
    rt = root[0]['Parent']
    n, d, k = shape([(r['Parent'], r['Child']) for r in rows if r['Parent'] != rt])
    sim[n].append((d, k))
def dist(ds): c = collections.Counter(ds); t = sum(c.values()); return {k: v / t for k, v in c.items()}
for lo, hi in [(5, 5), (6, 8), (9, 15), (16, 30)]:
    R = [v for v in real.values() if lo <= v[0] <= hi]
    nd = collections.Counter(v[0] for v in R)
    # diplosim weighted by real n distribution
    sd = collections.Counter()
    for n, cnt in nd.items():
        for k, p in dist([d for d, _ in sim[n]]).items(): sd[k] += p * cnt / len(R)
    rd = dist([v[1] for v in R])
    tvd = 0.5 * sum(abs(rd.get(k, 0) - sd.get(k, 0)) for k in set(rd) | set(sd))
    poly = np.mean([v[2] >= 3 for v in R])
    print(f'n {lo}-{hi}: real trees {len(R)} mean depth {np.mean([v[1] for v in R]):.2f}; diplosim weighted mean {sum(k*p for k,p in sd.items()):.2f}; TVD (full diplosim pool, n-weighted) {tvd:.3f}; real poly {poly:.2f}')
    if lo == 5: print('  real depth', {k: round(v, 2) for k, v in sorted(rd.items())}, ' diplosim', {k: round(v, 2) for k, v in sorted(sd.items())})
# real n=5 without polytomy
R5 = [v for v in real.values() if v[0] == 5]
print('real n5 no-poly depth counts', collections.Counter(v[1] for v in R5 if v[2] < 3))
