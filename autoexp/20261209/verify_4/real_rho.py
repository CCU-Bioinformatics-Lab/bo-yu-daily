"""Item 3 real: trunk_rho.py logic on HG008/HCC1395 stage1, plus variants: 1+1 only, drop A-branch sites (HG008),
drop top 2%/5% |z|, by depth tercile; hVAF of A-branch / main sites in the pooled trunk."""
import csv, re
import numpy as np
B = '/bip8_disk/boyu114/main_work/autoexp/20261209'; R = '/bip8_disk/boyu114/autoexp_20261208b_data'
br = {}
for l in open('/bip8_disk/boyu114/main_work/lab_report/hg008_tree/2026-12-03_clone_tree_in_p23_bulk/sites.tsv'):
    c, p, _, _, b = l.split()[:5]; br[f'{c}:{p}'] = b
def est(a, d, cap=0.9995):
    a, d = np.asarray(a, float), np.asarray(d, float); p = min(a.sum()/d.sum(), cap)
    return max(((a-d*p)**2/(d*p*(1-p))).mean()-1, 0)/(d.mean()-1), p, len(a)
for name in ('hg008', 'hcc1395'):
    S1 = f'{B}/run_try13_real/{name}_s1'
    rates = [float(x) for x in re.search(r'haplotype VAF \[([^\]]*)\]', open(S1+'.log').read()).group(1).split(',')]
    tc = {str(i) for i, r in enumerate(rates) if r > 0.9}
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(S1+'.precluster.tsv'), delimiter='\t')}
    rows = []
    for r in csv.DictReader(open(f'{R}/{name}_real/data_hp.tsv'), delimiter='\t'):
        if r['snv_hp'] not in ('HP1', 'HP2') or cl.get(r['mutation_id']) not in tc: continue
        h = r['snv_hp'][-1]; o = '1' if h == '2' else '2'
        if abs(float(r['cn_hp'+h]) - 1) > 0.05: continue
        a = int(r['alt_hp'+h]); d = a + int(r['ref_hp'+h])
        if d >= 15: rows.append((a, d, float(r['cn_hp'+o]), r['mutation_id']))
    a = np.array([x[0] for x in rows], float); d = np.array([x[1] for x in rows], float); co = np.array([x[2] for x in rows])
    ids = [x[3] for x in rows]
    print(f'== {name}: stage1 rates {rates}')
    r0, p0, n0 = est(a, d); print(f'  as trunk_rho.py: n {n0} p {p0:.4f} rho {r0:.4f}')
    cn_counts = {c: int((co == c).sum()) for c in np.unique(co)}
    print('  other-HP CN among pooled:', cn_counts)
    for c in np.unique(co):
        k = co == c
        if k.sum() >= 100: print(f'  other-HP CN {c:g}: n {k.sum()} p {a[k].sum()/d[k].sum():.4f} rho {est(a[k], d[k])[0]:.4f}')
    k11 = np.isclose(co, 1); aa, dd = a[k11], d[k11]
    p = aa.sum()/dd.sum(); z = (aa-dd*p)/np.sqrt(dd*p*(1-p)); o = np.argsort(-(z**2))
    for f in (0.02, 0.05):
        keep = o[int(f*len(aa)):]; print(f'  1+1 drop top {f:.0%} |z|: rho {est(aa[keep], dd[keep])[0]:.4f}')
    t = np.quantile(dd, [1/3, 2/3])
    for lo, hi, lab in ((0, t[0], 'low'), (t[0], t[1], 'mid'), (t[1], 1e9, 'high')):
        k = (dd >= lo) & (dd < hi); print(f'  1+1 depth {lab} (mean {dd[k].mean():.0f}): rho {est(aa[k], dd[k])[0]:.4f}')
    if name == 'hg008':
        lab = np.array([br.get(m, 'unsampled') for m in ids])
        for b in ('main', 'A_not3E4'):
            k = lab == b
            if k.any(): print(f'  {b} in pooled trunk: n {k.sum()} hVAF {a[k].sum()/d[k].sum():.3f} rho {est(a[k], d[k])[0] if k.sum()>=30 else float("nan"):.4f}')
        k = lab != 'A_not3E4'; print(f'  without A sites: rho {est(a[k], d[k])[0]:.4f}')
        # how much would ~6% A-like SNVs at hVAF 0.88 inflate rho if trunk were BB(0.977, 0.010)?
        rng = np.random.default_rng(5); vals = []
        for _ in range(100):
            n = len(dd); w = int(0.06*n); q = rng.beta(0.977*99, 0.023*99, n); q[:w] = rng.beta(0.88*99, 0.12*99, w)
            x = rng.binomial(dd.astype(int), q); vals.append(est(x, dd)[0])
        print(f'  synthetic: BB(0.977,rho 0.010) + 6% SNVs at hVAF 0.88, real depths -> rho-hat median {np.median(vals):.4f}')
        vals = []
        for _ in range(100):
            q = rng.beta(0.977*99, 0.023*99, len(dd)); x = rng.binomial(dd.astype(int), q); vals.append(est(x, dd)[0])
        print(f'  synthetic: BB(0.977,rho 0.010) alone -> rho-hat median {np.median(vals):.4f}')
        vals = []
        for _ in range(100):
            eps = np.clip(rng.normal(0.023, 0.02, len(dd)), 0, 0.5); x = rng.binomial(dd.astype(int), 1-eps); vals.append(est(x, dd)[0])
        print(f'  synthetic: site-varying leak eps~N(0.023,0.02) clipped, no other noise -> rho-hat median {np.median(vals):.4f}')
