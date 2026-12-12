"""simcmp 2026-12-12: copy of autoexp/20261211b/explore_1/work/annotate.py, output to the simcmp data folder.
Per-SNV annotation for explore_1: Wakhan CN (chosen solution), own HP, own-HP copy count, hVAF, multiplicity estimate.
Usage: python3 annotate.py LINE SOLUTION  -> work/snv_<LINE>_<SOLUTION>.tsv.gz
CN: Wakhan per-solution HP_1 / HP_2 segment beds (col 5 integer CN; HP labels NOT used -> major/minor only).
own HP = HP with more phased alt reads (20261210 per-SNV table); own copies c_own = major if the own HP has the larger
local germline-het tumour depth (loc_hp*, same PS orientation) else minor.  m_est = round(hVAF * c_own), clipped 1..c_own.
"""
import sys, glob, numpy as np, pandas as pd
LINE, SOL = sys.argv[1], sys.argv[2]
WN = {'HCC1395': 'H1395'}.get(LINE, LINE)
P = '/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'
C = f'/bip8_disk/boyu114/autoexp_20261211b_data/explore_1/castle/castle_benchmarks/wakhan/wakhan_{WN}/wakhan/{SOL}/bed_output/'
W = '/bip8_disk/boyu114/simcmp_20261212_data/real/'


def seg(fn):
    s = pd.read_csv(fn, sep='\t', comment='#', header=None, usecols=[0, 1, 2, 4], names=['chrom', 'start', 'end', 'cn'])
    return s


def lookup(d, s):
    out = np.full(len(d), np.nan)
    for c, g in d.groupby('chrom'):
        t = s[s.chrom == c].sort_values('start')
        if len(t) == 0:
            continue
        i = np.searchsorted(t.start.values, g.pos.values, side='right') - 1
        ii = np.clip(i, 0, None)
        ok = (i >= 0) & (t.end.values[ii] >= g.pos.values)
        v = np.round(t.cn.values[ii]).astype(float); v[~ok] = np.nan
        out[d.index.get_indexer(g.index)] = v
    return out


d = pd.read_csv(P + f'{LINE}.snv.tsv.gz', sep='\t')
a = lookup(d, seg(glob.glob(C + '*_copynumbers_segments_HP_1.bed')[0]))
b = lookup(d, seg(glob.glob(C + '*_copynumbers_segments_HP_2.bed')[0]))
d['maj'] = np.fmax(a, b); d['mnr'] = np.fmin(a, b)
d = d[d.maj.notna() & d.mnr.notna()].copy()
d['maj'] = d.maj.astype(int); d['mnr'] = d.mnr.astype(int)
d['state'] = d.maj.astype(str) + '+' + d.mnr.astype(str)
a1, a2 = d.hp1_alt, d.hp2_alt
d['own'] = np.where(a1 >= a2, 1, 2)
d['phased_alt'] = a1 + a2
d['alt_own'] = np.where(d.own == 1, a1, a2); d['ref_own'] = np.where(d.own == 1, d.hp1_ref, d.hp2_ref)
d['alt_oth'] = np.where(d.own == 1, a2, a1); d['ref_oth'] = np.where(d.own == 1, d.hp2_ref, d.hp1_ref)
d['hvaf'] = d.alt_own / (d.alt_own + d.ref_own).replace(0, np.nan)
h1 = d.loc_hp1.fillna(0).astype(float); h2 = d.loc_hp2.fillna(0).astype(float)
lo = np.where(d.own == 1, h1, h2); lt = np.where(d.own == 1, h2, h1)
d['loc_ownfrac'] = lo / np.where(lo + lt > 0, lo + lt, np.nan)
d['own_major'] = d.loc_ownfrac > 0.5
d['c_own'] = np.where(d.maj == d.mnr, d.maj, np.where(d.own_major, d.maj, d.mnr))
d['m_est'] = np.clip(np.round(d.hvaf * d.c_own), 1, np.maximum(d.c_own, 1))
d['dep_own'] = d.alt_own + d.ref_own
d['dep_oth'] = d.alt_oth + d.ref_oth
d['unph'] = (d.unphased_ref + d.unphased_alt) / (d.ref_count + d.alt_count).replace(0, np.nan)
keep = ['chrom', 'pos', 'ref', 'alt', 'depth', 'ref_count', 'alt_count', 'hp1_ref', 'hp1_alt', 'hp2_ref', 'hp2_alt',
        'unphased_ref', 'unphased_alt', 'ps', 'maj', 'mnr', 'state', 'own', 'phased_alt', 'alt_own', 'ref_own', 'alt_oth',
        'ref_oth', 'hvaf', 'loc_ownfrac', 'own_major', 'c_own', 'm_est', 'dep_own', 'dep_oth', 'unph', 'normal_alt']
d[keep].to_csv(W + f'snv_{LINE}_{SOL}.tsv.gz', sep='\t', index=False)
print(LINE, SOL, len(d), d.state.value_counts().head(10).to_dict())
