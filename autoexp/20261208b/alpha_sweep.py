"""Attempt 4: diplosim --clone-alpha vs TRACERx per-region cluster CCF spacing (5 clusters per region).
Usage: python3 autoexp/20261208b/alpha_sweep.py OUT_DIR"""
import csv, collections, subprocess, sys, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
P = '/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002/derived_tsv/'
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
DIP = 'diplosim/target/release/diplosim'

def gaps(ccfs):
    L = sorted(ccfs, reverse=True); return [a - b for a, b in zip(L, L[1:])]

def ks(x, y):
    import bisect
    xs, ys = sorted(x), sorted(y); pts = sorted(set(xs) | set(ys))
    return max(abs(bisect.bisect_right(xs, v) / len(xs) - bisect.bisect_right(ys, v) / len(ys)) for v in pts)

hist = {r['tumour_id']: r for r in csv.DictReader(open(P + 'tumour_histology.tsv'), delimiter='\t')}
hcol = [c for c in next(iter(hist.values())) if 'hist' in c.lower()][0]
nsnv = collections.Counter()
for r in csv.DictReader(open(P + 'mutation_table.tsv'), delimiter='\t'):
    if r['cleanCluster_SC'] == 'TRUE': nsnv[(r['tumour_id'], r['PyCloneCluster_SC'])] += 1
reg = collections.defaultdict(list); tum = {}
for r in csv.DictReader(open(P + 'cluster_ccf_region.tsv'), delimiter='\t'):
    c = float(r['ccf_pct']) / 100
    if c > 0 and nsnv[(r['tumour_id'], r['cluster'])] >= 5:
        reg[r['region']].append(c); tum[r['region']] = r['tumour_id']
real = {'LUAD': [], 'LUSC': []}
for k, v in reg.items():
    if len(v) == 5:
        h = hist.get(tum[k], {}).get(hcol, '')
        for key in real:
            if key in h: real[key].append(gaps(v))

def sim(alpha, seed):
    d = OUT / f'a{alpha}' / f's{seed}'
    if not (d / 'diplosim_cloneprops.tsv').exists():
        subprocess.run([DIP, '--n-clones', '5', '--n-snv', '50', '--coverage', '30', '--min-tumour-purity', '1',
                        '--max-tumour-purity', '1', '--clone-alpha', str(alpha), '--seed', str(seed), '--out', str(d)],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    props = {r[0]: float(r[1]) for r in csv.reader(open(d / 'diplosim_cloneprops.tsv'), delimiter='\t') if r and r[0][0].isdigit()} if (d / 'diplosim_cloneprops.tsv').exists() else None
    return d

rows = []
res = {}
for key in real:
    g = [x for L in real[key] for x in L]
    res[key] = g
print('real regions with 5 clusters: LUAD', len(real['LUAD']), 'LUSC', len(real['LUSC']))
json.dump({k: v for k, v in res.items()}, open(OUT / 'real_gaps.json', 'w'))

def ccfs_of(d):
    props = {}
    for r in csv.DictReader(open(d / 'diplosim_cloneprops.tsv'), delimiter='\t'):
        if r['Is_Normal'] == 'No': props[r['Clone']] = float(r['Proportion'])
    kids = collections.defaultdict(list)
    for r in csv.DictReader(open(d / 'diplosim_treeedges.tsv'), delimiter='\t'):
        kids[r['Parent']].append(r['Child'])
    def tot(n): return props.get(n, 0) + sum(tot(k) for k in kids[n])
    return [tot(c) for c in props]

ALPHAS = [0.2, 0.3, 0.5, 0.7, 1, 1.5, 2]
N = 300
with ThreadPoolExecutor(20) as ex:
    for a in ALPHAS:
        list(ex.map(lambda s: sim(a, s), range(1, N + 1)))
out = []
for a in ALPHAS:
    g = []; anyc = 0
    for s in range(1, N + 1):
        d = OUT / f'a{a}' / f's{s}'
        if not (d / 'diplosim_cloneprops.tsv').exists(): continue
        gg = gaps([c for c in ccfs_of(d) if c > 0]); g += gg; anyc += any(x < 0.05 for x in gg)
    luad = res['LUAD']
    out.append([a, len(g), round(sum(x < 0.05 for x in g) / len(g), 3), round(ks(g, luad), 3)])
lu = res['LUAD']
print('LUAD real: frac<0.05 %.3f  pairs %d' % (sum(x < 0.05 for x in lu) / len(lu), len(lu)))
print('alpha  pairs  frac<0.05  KS_vs_LUAD')
for r in out: print(*r)
json.dump(out, open(OUT / 'sweep.json', 'w'))
