"""Trunk cluster (r0.02) split by copy state (1+1 vs own1+other0) x branch (main vs rest), bootstrap CI (DI estimator as LOG)."""
import csv, collections
import numpy as np
rng = np.random.default_rng(2)
H = '/bip8_disk/boyu114/autoexp_20261208b_data/hg008_real/data_hp.tsv'
br = {f'{l.split()[0]}:{l.split()[1]}': l.split()[4] for l in open('lab_report/hg008_tree/2026-12-03_clone_tree_in_p23_bulk/sites.tsv')}
cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open('autoexp/20261209/run_hg008_rho/r0.02.precluster.tsv'), delimiter='\t')}
def di(a, d):
    p = a.sum() / d.sum(); D = np.mean((a - d*p)**2 / (d*p*(1-p))); return (D - 1) / (d.mean() - 1)
g = collections.defaultdict(list)
for r in csv.DictReader(open(H), delimiter='\t'):
    if r['snv_hp'] == 'NA' or cl[r['mutation_id']] != '0': continue
    h = r['snv_hp'][-1]; o = '1' if h == '2' else '2'
    if r['cn_hp'+h] != '1': continue
    a = int(r['alt_hp'+h]); d = a + int(r['ref_hp'+h])
    if d < 15: continue
    st = f"1+{r['cn_hp'+o]}"; b = 'main' if br.get(r['mutation_id']) == 'main' else 'rest'
    g[(st, b)].append((a, d))
for k in sorted(g):
    a = np.array([x[0] for x in g[k]], float); d = np.array([x[1] for x in g[k]], float); n = len(a)
    bs = [di(a[i], d[i]) for i in (rng.integers(0, n, n) for _ in range(2000))]
    print(f'{k}: n {n} hVAF {a.sum()/d.sum():.3f} rho_DI {di(a,d):.4f} boot95 [{np.percentile(bs,2.5):.4f},{np.percentile(bs,97.5):.4f}] frac<0.9 {(a/d<0.9).mean():.3f}')
