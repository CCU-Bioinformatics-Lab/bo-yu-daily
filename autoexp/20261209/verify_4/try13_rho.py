"""Item 3: per-tree rho-hat (recomputed from stage1 with trunk_rho.py logic) vs truth; composition of the
pooled 'trunk' set; oracle rho-hat on true trunk SNVs only (same estimator, same filters)."""
import csv, re, glob, subprocess, statistics as st
import numpy as np
B = '/bip8_disk/boyu114/main_work/autoexp/20261209'; R = '/bip8_disk/boyu114/autoexp_20261209_data'
G = [('l06c3', 'leak_r0.006/c3', 0.006), ('l06c5', 'leak_r0.006/c5', 0.006), ('l12c3', 'leak_r0.012/c3', 0.012),
     ('l12c5', 'leak_r0.012/c5', 0.012), ('h06c3', 'hprho_0.006/c3', 0.006), ('h06c5', 'hprho_0.006/c5', 0.006), ('n0c3', 'noise_r0/c3', 0.0)]
def est(a, d, cap=0.9995):
    a, d = np.array(a, float), np.array(d, float)
    if len(a) < 30: return 0.0, np.nan
    p = min(a.sum() / d.sum(), cap); D = ((a - d*p)**2 / (d*p*(1-p))).mean()
    return max((D - 1) / (d.mean() - 1), 0.0), p
rows_all = []
for tag, g, true in G:
    hats, ors, mism = [], [], 0
    for s in range(951, 971):
        I = f'{R}/{g}/in{s}'; S1 = f'{B}/run_try13_{tag}/stage1/r_s{s}'
        got = float(open(f'{B}/run_try13_{tag}/r_s{s}.rho').read().split()[-1])
        rates = [float(x) for x in re.search(r'haplotype VAF \[([^\]]*)\]', open(S1 + '.log').read()).group(1).split(',')]
        trunkc = {str(i) for i, r in enumerate(rates) if r > 0.9}
        cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(S1 + '.precluster.tsv'), delimiter='\t')}
        tc = {r['mutation_id']: float(r['true_ccf']) for r in csv.DictReader(open(f'{I}/truth.tsv'), delimiter='\t')}
        sel, ora = [], []
        for r in csv.DictReader(open(f'{I}/data_hp.tsv'), delimiter='\t'):
            if r['snv_hp'] not in ('HP1', 'HP2'): continue
            h = r['snv_hp'][-1]
            if abs(float(r['cn_hp'+h]) - 1) > 0.05: continue
            a = int(r['alt_hp'+h]); d = a + int(r['ref_hp'+h])
            if d < 15: continue
            if cl.get(r['mutation_id']) in trunkc: sel.append((a, d, tc[r['mutation_id']]))
            if tc[r['mutation_id']] >= 0.999: ora.append((a, d))
        hat, p = est([x[0] for x in sel], [x[1] for x in sel]); orc, _ = est(*zip(*ora)) if ora else (0, 0)
        if abs(round(hat, 5) - got) > 1e-9: mism += 1
        non = [x[2] for x in sel if x[2] < 0.999]
        tt = sorted(float(r['true_ccf']) for r in csv.DictReader(open(f'{I}/truth_tree.tsv'), delimiter='\t'))
        hats.append(got); ors.append(orc)
        rows_all.append((tag, s, true, got, orc, len(sel), len(non), (round(min(non), 3), round(max(non), 3)) if non else '-', rates, tt))
    print(f'{tag} true {true}: rho-hat median {st.median(hats):.4f} [min {min(hats):.4f}, max {max(hats):.4f}]  oracle(true trunk) median {st.median(ors):.4f}  recompute mismatch {mism}')
print('\nlargest |log(rho-hat/true)| (leak groups) and all with non-trunk SNVs pooled >= 5:')
lk = [x for x in rows_all if x[0].startswith('l')]
lk.sort(key=lambda x: -abs(np.log(max(x[3], 1e-4) / x[2])))
for x in lk[:10]: print('  ', x[0], x[1], f'true {x[2]} hat {x[3]:.4f} oracle {x[4]:.4f} pooled {x[5]} nonTrunk {x[6]} ccf {x[7]} stage1 {x[8]} truthCCF {x[9]}')
print('trees (any group) with nonTrunk>=5 in pooled set:')
for x in rows_all:
    if x[6] >= 5: print('  ', x[0], x[1], f'hat {x[3]:.4f} oracle {x[4]:.4f} nonTrunk {x[6]} ccf {x[7]} truthCCF {x[9]}')
