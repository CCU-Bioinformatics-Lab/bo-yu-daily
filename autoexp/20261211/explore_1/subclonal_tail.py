"""Shape of the subclonal part: x = hVAF*c_own (cell fraction for multiplicity 1), SNVs with own-HP depth>=20 and x<0.8.
Histogram + neutral-tail test (cumulative count M(x) of SNVs with x>=f vs 1/f linear: R^2), real vs sim."""
import pandas as pd, numpy as np
W='/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/work/'
bins=np.arange(0.05,0.85,0.05)
def rep(lab,x):
    x=x[(x>=0.08)&(x<0.8)]
    h,_=np.histogram(x,bins)
    f=np.linspace(0.1,0.6,11); M=np.array([(x>=v).sum() for v in f])
    A=np.vstack([1/f,np.ones_like(f)]).T; c,res,_,_=np.linalg.lstsq(A,M,rcond=None)
    r2=1-((M-A@c)**2).sum()/((M-M.mean())**2).sum()
    print(f'{lab:24s} n={len(x):5d} R2_1/f={r2:.3f} hist(0.05..0.8 by .05)=',' '.join(f'{v/len(x):.2f}' for v in h))
for line in ['H1437','H2009','HCC1395','HCC1937','HCC1954']:
    d=pd.read_csv(W+f'real_{line}.tsv.gz',sep='\t')
    d=d[(d.dep_own>=20)&(d.alt_own>=2)&(d.c_own>=1)&(d.state!='0+0')]
    rep('real_'+line,(d.hvaf*d.c_own).values); 
for cfg in ['HCC1937_wgdtrue','H1437_wgdfalse']:
    d=pd.read_csv(W+f'sim_{cfg}.tsv.gz',sep='\t')
    cown=np.where(d.own_major,d.state.str.split('+').str[0].replace('sub','0'),d.state.str.split('+').str[-1].replace('sub','0')).astype(float)
    d=d[(d.dep_own>=20)&(d.alt_own>=2)]; cown=cown[d.index]
    rep('sim_'+cfg,(d.hvaf*cown).values)
