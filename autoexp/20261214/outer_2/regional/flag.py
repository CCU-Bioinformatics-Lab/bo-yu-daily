"""Share of truncal excess variance due to ref>=30% sites, and whether a germline +-10 kb alt-frac flag catches them."""
import sys
import numpy as np, pandas as pd
for plat, dp, lp, hp in [('ONT', '/bip8_disk/boyu114/hg008_haploclone/c4/data_hp.tsv', '/bip8_disk/boyu114/hg008_haploclone/input/labels.tsv', sys.argv[1] + '/ont_hets.tsv'),
                         ('PacBio', '/bip8_disk/boyu114/hg008_haploclone_pacbio/input/data_hp.tsv', '/bip8_disk/boyu114/hg008_haploclone_pacbio/input/labels.tsv', sys.argv[1] + '/pacbio_hets.tsv')]:
    d = pd.read_csv(dp, sep='\t').merge(pd.read_csv(lp, sep='\t')[['mutation_id', 'layer']])
    d = d[(d.layer == 'truncal') & d.snv_hp.isin(['HP1', 'HP2'])].copy()
    h1 = d.snv_hp == 'HP1'
    d['alt'] = np.where(h1, d.alt_hp1, d.alt_hp2); d['n'] = d.alt + np.where(h1, d.ref_hp1, d.ref_hp2)
    d = d[d.n >= 5].copy(); d['v'] = d.alt / d.n
    d['chrom'] = d.mutation_id.str.split('_').str[0]; d['pos'] = d.mutation_id.str.split('_').str[1].astype(int)
    p0 = d.alt.sum() / d.n.sum()
    ex = lambda x, p: x.v.var() - (p * (1 - p) / x.n).mean()
    e_all = ex(d, p0); k = d[d.v > 0.7]; e_k = ex(k, k.alt.sum() / k.n.sum())
    print(f'{plat}: excess all={e_all:.5f} without ref>=30% (n drop={len(d) - len(k)})={e_k:.5f} -> outliers carry {1 - e_k / e_all:.0%}')
    g = pd.read_csv(hp, sep='\t'); g = g[g.one_one == 1]; g['m'] = g.altHP_alt + g.altHP_ref
    gs = {c: x.sort_values('pos') for c, x in g.groupby('chrom')}
    fr = []
    for _, r in d.iterrows():
        x = gs.get(r.chrom)
        a, b = np.searchsorted(x.pos.values, r.pos - 10000), np.searchsorted(x.pos.values, r.pos + 10000)
        s = x.iloc[a:b]; fr.append(s.altHP_alt.sum() / s.m.sum() if s.m.sum() >= 20 else np.nan)
    d['gf'] = fr
    for t in [0.9, 0.8]:
        f = d.gf < t; o = d.v <= 0.7
        print(f'  flag germ+-10kb altfrac<{t}: flagged={f.sum()} ({f.mean():.1%}); outliers caught {(f & o).sum()}/{o.sum()}; '
              f'no germ data among outliers {(d.gf.isna() & o).sum()}')
