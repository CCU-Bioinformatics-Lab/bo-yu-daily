"""AUC (P(FP feature > TP feature)) per VAF stratum, Spearman with HP pattern, and high-VAF single-HP FP inspection.
Usage: python3 -I fp_feature_stats.py site_features.tsv OUTDIR
"""
import sys, math
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, fisher_exact

df = pd.read_csv(sys.argv[1], sep='\t')
out = sys.argv[2]
df['alt_ph'] = df.alt_hp1 + df.alt_hp2
df['both_hp'] = np.where(df.alt_ph > 0, ((df.alt_hp1 > 0) & (df.alt_hp2 > 0)).astype(float), np.nan)
df['minor_hp_alt_frac'] = np.where(df.alt_ph > 0, np.minimum(df.alt_hp1, df.alt_hp2) / df.alt_ph, np.nan)
df['alt_phased_frac'] = df.alt_ph / (df.alt_ph + df.alt_unph)
df['norm_vaf'] = df.n_norm_alt / (df.n_norm_alt + df.n_norm_ref)
df['norm_has_alt'] = (df.n_norm_alt >= 1).astype(int)
df['cpg_site'] = df.cpg_site.astype(int)
feats = [c for c in df.columns if c.startswith(('alt_', 'ref_', 'd_', 'meth_')) and c not in ('alt_hp1', 'alt_hp2', 'alt_unph', 'alt', 'ref', 'ref_hp1', 'ref_hp2')]
feats += ['ref_hpoly', 'cpg_site', 'n_het_20kb', 'n_alt_reads', 'n_ref_reads', 'qual', 'vaf', 'norm_vaf', 'norm_has_alt', 'minor_hp_alt_frac', 'both_hp']
feats = list(dict.fromkeys(feats))
strata = {'lt0.2(TP<0.3)': (df.stratum == 'lt0.2') & (df.label == 'FP') | (df.label == 'TP') & (df.vaf < 0.3),
          'lt0.2': df.stratum == 'lt0.2', '0.2-0.4': df.stratum == '0.2-0.4', 'ge0.4': df.stratum == 'ge0.4', 'all': df.vaf >= 0}
rows = []
for f in feats:
    for sn, m in strata.items():
        d = df[m]
        a = d.loc[d.label == 'FP', f].dropna().astype(float)
        b = d.loc[d.label == 'TP', f].dropna().astype(float)
        if len(a) < 5 or len(b) < 5:
            continue
        u, p = mannwhitneyu(a, b)
        fp_d = df[df.label == 'FP'][[f, 'both_hp']].dropna() if f != 'both_hp' else df.iloc[:0][['both_hp']]
        rho = spearmanr(fp_d[f], fp_d.both_hp).statistic if len(fp_d) > 10 and fp_d[f].nunique() > 1 else np.nan
        rows.append(dict(feature=f, stratum=sn, n_fp=len(a), n_tp=len(b), med_fp=a.median(), med_tp=b.median(),
                         auc=u / (len(a) * len(b)), p=p, rho_bothhp_fp=rho))
r = pd.DataFrame(rows)
r['sep'] = (r.auc - 0.5).abs()
r.to_csv(f'{out}/feature_auc.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
for sn in strata:
    print('==', sn)
    print(r[r.stratum == sn].sort_values('sep', ascending=False).head(18).to_string(index=False, float_format=lambda x: f'{x:.3g}'))
# step 4: high-VAF single-HP FP
fp = df[df.label == 'FP'].copy()
hpmax = np.where(fp.alt_hp1 >= fp.alt_hp2, fp.alt_hp1 / (fp.alt_hp1 + fp.ref_hp1).clip(lower=1), fp.alt_hp2 / (fp.alt_hp2 + fp.ref_hp2).clip(lower=1))
fp['hvaf'] = hpmax
sel = fp[(fp.vaf >= 0.4) & (fp.both_hp == 0) & (fp.hvaf >= 0.9) & (fp.alt_ph >= 3)]
tp = df[(df.label == 'TP') & (df.vaf >= 0.4)]
tpv = np.where(tp.alt_hp1 >= tp.alt_hp2, tp.alt_hp1 / (tp.alt_hp1 + tp.ref_hp1).clip(lower=1), tp.alt_hp2 / (tp.alt_hp2 + tp.ref_hp2).clip(lower=1))
tps = tp[(tp.both_hp == 0) & (tpv >= 0.9) & (tp.alt_ph >= 3)]
sel.to_csv(f'{out}/fp_highvaf_singlehp.tsv', sep='\t', index=False)
print('\n== step4 FP vaf>=0.4 single-HP hVAF>=0.9:', len(sel), 'of FP ge0.4', (fp.vaf >= 0.4).sum(), '| TP same pattern', len(tps), 'of', len(tp))
for name, d in (('FP_sel', sel), ('TP_same', tps), ('FP_all', fp), ('TP_all', df[df.label == 'TP'])):
    print(name, 'n', len(d), 'normal alt>=1', (d.n_norm_alt >= 1).mean().round(3), 'alt>=2', (d.n_norm_alt >= 2).mean().round(3),
          'normVAF>=0.1', (d.norm_vaf >= 0.1).mean().round(3), 'med normdepth', (d.n_norm_alt + d.n_norm_ref).median(),
          'med vaf', d.vaf.median().round(3), 'med qual', d.qual.median().round(2), 'med hpoly', d.ref_hpoly.median(),
          'med alt_loc_mm', d.alt_loc_mm.median().round(2), 'med d_meth', d.d_meth.median().round(3))
print(sel[['chrom', 'pos', 'ref', 'alt', 'vaf', 'qual', 'alt_hp1', 'ref_hp1', 'alt_hp2', 'ref_hp2', 'n_norm_alt', 'n_norm_ref', 'ref_hpoly', 'ctx', 'alt_mapq', 'alt_loc_mm']].head(40).to_string(index=False))
