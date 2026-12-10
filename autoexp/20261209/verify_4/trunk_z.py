"""Item 2: sim trunk (true CCF 1, 1+1, own depth>=15) vs real HG008 trunk cluster (1+1, own depth>=15).
Counts, rates, z quantiles, depth quantiles, and parametric BB at real depths."""
import csv, glob, sys
import numpy as np
rng = np.random.default_rng(7)
Q = [0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5]
def z_of(a, d, p=None):
    p = a.sum() / d.sum() if p is None else p
    return (a - d * p) / np.sqrt(d * p * (1 - p)), p
def rho(a, d):
    p = a.sum() / d.sum(); return (((a - d*p)**2 - d*p*(1-p)).sum() / (d*(d-1)*p*(1-p)).sum())
def show(name, a, d, z):
    print(f'{name}: n {len(a)} hVAF {a.sum()/d.sum():.4f} rho_mom {rho(a,d):.4f} z<-3 {np.sum(z<-3)} ({np.mean(z<-3):.2%}) z>3 {np.sum(z>3)} '
          f'hVAF<0.85 {np.mean(a/d<0.85):.2%} hVAF<0.8 {np.mean(a/d<0.8):.2%}')
    print('   z quantiles', ' '.join(f'{q}:{np.quantile(z,q):.2f}' for q in Q))
    print('   depth quantiles', ' '.join(f'{q}:{np.quantile(d,q):.0f}' for q in (0.05, 0.25, 0.5, 0.75, 0.95)), f'mean {d.mean():.1f}')
def load_sim(dirs):
    A, D = [], []
    for I in dirs:
        tr = {r['mutation_id'] for r in csv.DictReader(open(f'{I}/truth.tsv'), delimiter='\t') if float(r['true_ccf']) >= 0.999}
        for r in csv.DictReader(open(f'{I}/data_hp.tsv'), delimiter='\t'):
            if r['mutation_id'] not in tr or r['snv_hp'] not in ('HP1', 'HP2'): continue
            h = r['snv_hp'][-1]; o = '1' if h == '2' else '2'
            if r['cn_hp'+h] != '1' or r['cn_hp'+o] != '1': continue
            a = int(r['alt_hp'+h]); d = a + int(r['ref_hp'+h])
            if d >= 15: A.append(a); D.append(d)
    return np.array(A, float), np.array(D, float)
R = '/bip8_disk/boyu114/autoexp_20261209_data'
for r in ('0.006', '0.012'):
    for cs in (('c3',), ('c5',), ('c3', 'c5')):
        dirs = sorted(d for c in cs for d in glob.glob(f'{R}/leak_r{r}/{c}/in*'))
        a, d = load_sim(dirs); z, p = z_of(a, d)
        show(f'SIM leak hp_rho {r} {"+".join(cs)} pooled p', a, d, z)
# real
H = '/bip8_disk/boyu114/autoexp_20261208b_data/hg008_real/data_hp.tsv'
cl = {x['mutation_id']: x['cluster_id'] for x in csv.DictReader(open('/bip8_disk/boyu114/main_work/autoexp/20261209/run_hg008_rho/r0.02.precluster.tsv'), delimiter='\t')}
A, D, M = [], [], []
for x in csv.DictReader(open(H), delimiter='\t'):
    if x['snv_hp'] not in ('HP1', 'HP2'): continue
    h = x['snv_hp'][-1]; o = '1' if h == '2' else '2'
    if x['cn_hp'+h] != '1' or x['cn_hp'+o] != '1': continue
    a = int(x['alt_hp'+h]); d = a + int(x['ref_hp'+h])
    if d >= 15: A.append(a); D.append(d); M.append(cl[x['mutation_id']])
A, D, M = np.array(A, float), np.array(D, float), np.array(M)
k = M == '0'; a, d = A[k], D[k]; z, p = z_of(a, d)
show('REAL HG008 trunk cluster0 (r0.02)', a, d, z)
# parametric: BB(p, rho) at real depths; expected z<-3 count and quantiles (z with fitted pooled p)
for rh in (0.0, 0.006, 0.012, 0.0175):
    cnt = []; qs = []
    for _ in range(200):
        q = rng.beta(p*(1-rh)/rh, (1-p)*(1-rh)/rh, len(d)) if rh > 0 else np.full(len(d), p)
        aa = rng.binomial(d.astype(int), q).astype(float); zz, _ = z_of(aa, d); cnt.append(np.sum(zz < -3)); qs.append([np.quantile(zz, x) for x in Q])
    qs = np.mean(qs, 0)
    print(f'  BB(p={p:.3f}, rho={rh}) at real depths: z<-3 mean {np.mean(cnt):.1f} [95% {np.percentile(cnt,2.5):.0f},{np.percentile(cnt,97.5):.0f}]; z quantiles', ' '.join(f'{x}:{v:.2f}' for x, v in zip(Q, qs)))
# real: mixture fit -- BB(rho small) trunk + extra low component? report hVAF histogram low region
hv = a / d
print('REAL trunk hVAF histogram (<0.9):', np.histogram(hv[hv < 0.9], bins=[0, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9])[0].tolist())
np.save('/tmp/claude-1024/s/307346713777/scratchpad/real_trunk.npy', np.vstack([a, d]))
