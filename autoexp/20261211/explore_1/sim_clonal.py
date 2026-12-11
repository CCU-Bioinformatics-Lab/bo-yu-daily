"""Sim summary restricted to clonal SNVs (TRUE_CCF==1); plus segment structure: CN-state switch rate between neighbouring SNVs (real vs sim)."""
import pandas as pd, numpy as np, sys, glob
sys.path.insert(0,'/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1')
from summ import summarize
W='/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/work/'
cols=['state','n','share_on_major','maj_c','maj_hq','maj_inmode','maj_mfrac','maj_lowsub','min_hq','min_inmode','f_noPhAlt']
for cfg in ['H1437_wgdfalse','HCC1954_wgdtrue','HCC1937_wgdtrue']:
    o=pd.read_csv(W+f'sim_{cfg}.tsv.gz',sep='\t'); o=o[o.ccf>=0.999]
    s=summarize(o); print(cfg,'clonal only'); print(s[[c for c in cols if c in s]].head(9).to_string(index=False,float_format=lambda x:f'{x:.3f}'))
# segment structure
S='/bip8_disk/boyu114/autoexp_20261211_data/explore_1/sims/'
for p in sorted(glob.glob(S+'H1437_wgdfalse_s1/diplosim.tsv'))+sorted(glob.glob(S+'HCC1954_wgdtrue_s1/diplosim.tsv')):
    d=pd.read_csv(p,sep='\t').sort_values(['CHR','POS'])
    st=d.CN_A.astype(str)+'+'+d.CN_B.astype(str)
    same=(d.CHR.values[1:]==d.CHR.values[:-1])
    sw=(st.values[1:]!=st.values[:-1])&same
    print(p.split('/')[-2],'neighbour CN-state switch frac',sw.sum()/same.sum(), 'median gap bp',np.median(np.diff(d.POS.values)[same]))
for line in ['H1437','H2009','HCC1954']:
    d=pd.read_csv(W+f'real_{line}.tsv.gz',sep='\t',usecols=['chrom','pos','state']).sort_values(['chrom','pos'])
    same=(d.chrom.values[1:]==d.chrom.values[:-1]); sw=(d.state.values[1:]!=d.state.values[:-1])&same
    print(line,'real neighbour CN-state switch frac',round(sw.sum()/same.sum(),4),'median gap',np.median(np.diff(d.pos.values)[same]))
