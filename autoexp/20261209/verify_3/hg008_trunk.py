"""Recompute HG008 within-HP dispersion by cluster / by 8-clone branch; bootstrap; raw-file HP check."""
import csv, collections, sys
import numpy as np
rng = np.random.default_rng(1)
H = '/bip8_disk/boyu114/autoexp_20261208b_data/hg008_real/data_hp.tsv'
SITES = 'lab_report/hg008_tree/2026-12-03_clone_tree_in_p23_bulk/sites.tsv'
RAW = 'lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv'
br = {}
for l in open(SITES):
    c, p, r, a, b = l.split()[:5]; br[f'{c}:{p}'] = b
def rho(a, d, p=None):
    a = np.asarray(a, float); d = np.asarray(d, float)
    if p is None: p = a.sum() / d.sum()
    num = ((a - d * p) ** 2 - d * p * (1 - p)).sum(); den = (d * (d - 1) * p * (1 - p)).sum()
    return num / den, p
rows = {}
for r in csv.DictReader(open(H), delimiter='\t'):
    if r['snv_hp'] == 'NA': continue
    h = r['snv_hp'][-1]; o = '1' if h == '2' else '2'
    if r['cn_hp' + h] != '1' or r['cn_hp' + o] != '1': continue
    a = int(r['alt_hp' + h]); d = a + int(r['ref_hp' + h])
    if d < 15: continue
    rows[r['mutation_id']] = (a, d, int(r['alt_hp' + o]), int(r['ref_hp' + o]))
print('1+1, own depth>=15:', len(rows))
for tag in ('r0.02', 'r0.009'):
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(f'autoexp/20261209/run_hg008_rho/{tag}.precluster.tsv'), delimiter='\t')}
    g = collections.defaultdict(list)
    for m, v in rows.items(): g[cl[m]].append((m,) + v)
    print(f'== {tag}')
    for c, L in sorted(g.items(), key=lambda x: -len(x[1])):
        a = [x[1] for x in L]; d = [x[2] for x in L]; rr, p = rho(a, d)
        print(f'  cluster {c}: n {len(L)} hVAF {p:.3f} rho_h {rr:.4f}')
    trunk = max(g, key=lambda c: len(g[c])); T = g[trunk]
    # branch composition of trunk cluster + A sites location
    comp = collections.Counter(br.get(x[0], 'unsampled') for x in T)
    print('  trunk branch comp:', dict(comp.most_common(8)))
    Aall = [m for m in rows if br.get(m, '').startswith('A_')]
    print('  A sites in rows:', len(Aall), 'in trunk:', sum(cl[m] == trunk for m in Aall), 'by cluster:', collections.Counter(cl[m] for m in Aall))
    if tag != 'r0.02': continue
    main = [x for x in T if br.get(x[0]) == 'main']; oth = [x for x in T if br.get(x[0]) != 'main']
    unsamp = [x for x in T if x[0] not in br]
    for name, L in (('main', main), ('non-main', oth), ('unsampled', unsamp)):
        a = np.array([x[1] for x in L]); d = np.array([x[2] for x in L]); rr, p = rho(a, d)
        ao = np.array([x[3] for x in L]); ro = np.array([x[4] for x in L])
        bs = [rho(a[i], d[i])[0] for i in (rng.integers(0, len(L), len(L)) for _ in range(2000))]
        print(f'  {name}: n {len(L)} hVAF {p:.3f} rho_h {rr:.4f} boot95 [{np.percentile(bs,2.5):.4f},{np.percentile(bs,97.5):.4f}]'
              f' ownref {1-p:.4f} otherHP alt frac {ao.sum()/(ao.sum()+ro.sum()):.4f} meandepth {d.mean():.1f} frac hVAF<0.9 {(a/d<0.9).mean():.3f}')
    # random subsets of size len(main) from non-main: how often rho <= main's
    a = np.array([x[1] for x in oth]); d = np.array([x[2] for x in oth]); rm = rho([x[1] for x in main], [x[2] for x in main])[0]
    sub = np.array([rho(a[i], d[i])[0] for i in (rng.choice(len(oth), len(main), replace=False) for _ in range(5000))])
    print(f'  random {len(main)}-subsets of non-main: median rho {np.median(sub):.4f}, P(rho<={rm:.4f}) {np.mean(sub<=rm):.3f}')
    # trunk dispersion after dropping low hVAF tail (absorbed subclone?)
    for cut in (0.9, 0.85, 0.8):
        k = np.array([x[1] / x[2] >= cut for x in T]); aa = np.array([x[1] for x in T])[k]; dd = np.array([x[2] for x in T])[k]
        print(f'  trunk keep hVAF>={cut}: n {k.sum()} rho_h {rho(aa, dd)[0]:.4f} (truncation biases rho down)')
    # alternative: is the excess from a few low-hVAF sites? per-SNV binomial z
    aa = np.array([x[1] for x in T]); dd = np.array([x[2] for x in T]); p = aa.sum() / dd.sum()
    z = (aa - dd * p) / np.sqrt(dd * p * (1 - p)); order = np.argsort(-(z ** 2))
    for f in (0.01, 0.02, 0.05):
        keep = order[int(f * len(T)):]
        print(f'  trunk drop top {f:.0%} |z|: rho_h {rho(aa[keep], dd[keep])[0]:.4f}')
    print(f'  z<-3 count {np.sum(z<-3)}, z>3 {np.sum(z>3)} of {len(T)}')
# raw file: are HP-mislabelled sites removed by >=90% rule?
raw = {}
for r in csv.DictReader(open(RAW), delimiter='\t'):
    raw[f"{r['chrom']}:{r['pos']}"] = r
dhp = {r['mutation_id']: r for r in csv.DictReader(open(H), delimiter='\t')}
print('== raw 1+1, alt_phased>=3: how many are NA in data_hp because alt split <90%')
tot = na_split = 0; fr = []
for k, r in raw.items():
    if r['cn_hp1'] != '1' or r['cn_hp2'] != '1': continue
    a1, a2 = int(r['alt_hp1']), int(r['alt_hp2'])
    if a1 + a2 < 3: continue
    tot += 1; mx = max(a1, a2) / (a1 + a2); fr.append(mx)
    if mx < 0.9: na_split += 1
fr = np.array(fr)
print(f'  sites {tot}, max-HP alt share <0.9: {na_split} ({na_split/tot:.3%}); share in [0.9,1): {np.mean((fr>=0.9)&(fr<1)):.3%}')
# for main sites in raw (no filter): own-HP ref and other-HP alt
for lab in ('main',):
    A = []
    for k, b in br.items():
        if b != lab or k not in raw: continue
        r = raw[k]
        if r['cn_hp1'] != '1' or r['cn_hp2'] != '1': continue
        a1, a2, r1, r2 = (int(r[c]) for c in ('alt_hp1', 'alt_hp2', 'ref_hp1', 'ref_hp2'))
        if a1 + a2 == 0: continue
        if a1 >= a2: A.append((a1, r1, a2, r2))
        else: A.append((a2, r2, a1, r1))
    A = np.array(A); share = A[:, 0] / (A[:, 0] + A[:, 2])
    print(f'  raw {lab} 1+1 sites {len(A)}: own-HP ref frac {A[:,1].sum()/(A[:,0].sum()+A[:,1].sum()):.4f}, other-HP alt frac {A[:,2].sum()/(A[:,2].sum()+A[:,3].sum()):.4f}, sites with major share<0.9: {(share<0.9).sum()}')
    inn = sum(1 for k, b in br.items() if b == lab and k in dhp)
    print(f'  {lab} sites in data_hp: {inn}/{sum(1 for b in br.values() if b==lab)}; in raw: {sum(1 for k,b in br.items() if b==lab and k in raw)}')
