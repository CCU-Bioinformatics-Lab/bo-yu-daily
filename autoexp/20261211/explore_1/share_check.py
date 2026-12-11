"""Share of SNVs on the gained HP in 2+1 vs that predicted from multiplicity (constant-rate clock), with phasing filters."""
import pandas as pd, numpy as np
W='/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/work/'
for line in ['H1437','H2009','HCC1395','HCC1937','HCC1954']:
    d=pd.read_csv(W+f'real_{line}.tsv.gz',sep='\t'); d=d[d.state=='2+1']
    d['unph']=(d.unphased_ref+d.unphased_alt)/d.depth
    d['vaf']=d.alt_count/d.depth
    nph=d[d.phased_alt==0]
    for lab,q in (('all',d),('unph<0.3',d[d.unph<0.3])):
        q=q[(q.phased_alt>=2)]
        share=q.own_major.mean()
        mj=q[q.own_major&(q.dep_own>=10)]
        m2=(mj.hvaf>0.75).mean(); m1=((mj.hvaf>0.25)&(mj.hvaf<=0.75)).mean()
        f=m2/(m1+m2); b=(1/f-1)/2; pred=(1+2*b)/(2+3*b)
        print(f'{line}\t{lab}\tn={len(q)}\tshare_major={share:.3f}\tm2frac={f:.2f}\tpred_share={pred:.3f}')
    print(f'{line}\tno-phased-alt n={len(nph)} ({len(nph)/len(d):.2f}), their VAF quartiles',np.round(np.quantile(nph.vaf,[.25,.5,.75]),2),'unph frac median',round(nph.unph.median(),2), 'has ps', round(nph.ps.notna().mean(),2))
