"""Try to reproduce LOG's 5,627/237/248 and rho_h numbers with alternative filters/estimators."""
import csv, collections
import numpy as np
H = '/bip8_disk/boyu114/autoexp_20261208b_data/hg008_real/data_hp.tsv'
br = {f'{l.split()[0]}:{l.split()[1]}': l.split()[4] for l in open('lab_report/hg008_tree/2026-12-03_clone_tree_in_p23_bulk/sites.tsv')}
cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open('autoexp/20261209/run_hg008_rho/r0.02.precluster.tsv'), delimiter='\t')}
def mom(a, d):
    p = a.sum() / d.sum(); return ((a - d*p)**2 - d*p*(1-p)).sum() / (d*(d-1)*p*(1-p)).sum()
def di(a, d):
    p = a.sum() / d.sum(); D = np.mean((a - d*p)**2 / (d*p*(1-p))); return D, (D - 1) / (d.mean() - 1)
for name, keep in (('own cn1 any other', lambda r, h, o: r['cn_hp'+h] == '1'),
                   ('1+1', lambda r, h, o: r['cn_hp'+h] == '1' and r['cn_hp'+o] == '1'),
                   ('major=minor=1', lambda r, h, o: r['major_cn'] == '1' and r['minor_cn'] == '1')):
  for mind in (15, 0):
    g = collections.defaultdict(list)
    for r in csv.DictReader(open(H), delimiter='\t'):
        if r['snv_hp'] == 'NA': continue
        h = r['snv_hp'][-1]; o = '1' if h == '2' else '2'
        if not keep(r, h, o): continue
        a = int(r['alt_hp'+h]); d = a + int(r['ref_hp'+h])
        if d < max(mind, 2): continue
        g[cl[r['mutation_id']]].append((a, d, br.get(r['mutation_id'], '')))
    out = []
    for c, L in sorted(g.items(), key=lambda x: -len(x[1])):
        a = np.array([x[0] for x in L], float); d = np.array([x[1] for x in L], float)
        D, r2 = di(a, d); out.append(f'{c}:n{len(L)} hVAF {a.sum()/d.sum():.3f} mom {mom(a,d):.4f} DI {D:.2f}->{r2:.4f}')
    T = g['0']; M = [x for x in T if x[2] == 'main']
    a = np.array([x[0] for x in M], float); d = np.array([x[1] for x in M], float)
    print(f'[{name}, d>={mind}]', ' | '.join(out), f'| main n{len(M)} mom {mom(a,d):.4f} DI->{di(a,d)[1]:.4f}')
