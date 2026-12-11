"""Standardise sims like real tables (own HP by alt reads after random unphasing at the line's phased-read fraction) and summarise per CN state."""
import pandas as pd, numpy as np, sys, glob, os
sys.path.insert(0,'/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1')
from summ import summarize
S='/bip8_disk/boyu114/autoexp_20261211_data/explore_1/sims/'
W='/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/work/'
PH={'H1437':0.86,'H2009':0.807,'HCC1395':0.47,'HCC1937':0.908,'HCC1954':0.841}
pd.set_option('display.width',250); pd.set_option('display.max_columns',40)
rng=np.random.default_rng(0); out=[]
for line,f in PH.items():
  for wgd in ('false','true'):
    fr=[]
    for p in sorted(glob.glob(S+f'{line}_wgd{wgd}_s*/diplosim.tsv')):
        d=pd.read_csv(p,sep='\t')
        o=pd.DataFrame()
        cnt={k:rng.binomial(d[k].values,f) for k in ('HP1_REF','HP1_ALT','HP2_REF','HP2_ALT')}
        a1,a2,r1,r2=cnt['HP1_ALT'],cnt['HP2_ALT'],cnt['HP1_REF'],cnt['HP2_REF']
        o['depth']=d.DEPTH; o['alt_count']=d.HP1_ALT+d.HP2_ALT
        o['unph_frac']=1-(a1+a2+r1+r2)/d.DEPTH.clip(lower=1)
        own1=a1>=a2
        o['alt_own']=np.where(own1,a1,a2); o['ref_own']=np.where(own1,r1,r2)
        o['alt_oth']=np.where(own1,a2,a1); o['ref_oth']=np.where(own1,r2,r1)
        o['dep_own']=o.alt_own+o.ref_own; o['dep_oth']=o.alt_oth+o.ref_oth
        o['hvaf']=o.alt_own/o.dep_own.replace(0,np.nan); o['phased_alt']=a1+a2
        ca,cb=d.CN_A.values,d.CN_B.values
        cown=np.where(own1,ca,cb); coth=np.where(own1,cb,ca)
        o['own_major']=cown>coth; o['loc_ownfrac']=cown/np.clip(ca+cb,1e-9,None)
        o['state']=[f'{int(max(x,y))}+{int(min(x,y))}' if x==int(x) and y==int(y) else 'sub' for x,y in zip(ca,cb)]
        o['true_own_ok']=(own1==(d.ALLELE.values=='A'))
        o['mut_cn']=d.MUT_CN; o['ccf']=d.TRUE_CCF
        fr.append(o)
    o=pd.concat(fr); o.to_csv(W+f'sim_{line}_wgd{wgd}.tsv.gz',sep='\t',index=False)
    s=summarize(o); s.insert(0,'cfg',f'{line}_wgd{wgd}'); out.append(s)
    print(s.head(8).to_string(index=False,float_format=lambda x:f'{x:.3f}'))
pd.concat(out).to_csv(W+'sim_state_summary.tsv',sep='\t',index=False)
