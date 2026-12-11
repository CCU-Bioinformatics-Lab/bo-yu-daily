"""Alt reads on both HPs (>=2 each) by total CN; and whether such SNVs have alt reads in another phase block (n_otherps>0)."""
import pandas as pd, numpy as np
W='/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/work/'
for line in ['H1437','H2009','HCC1395','HCC1937','HCC1954']:
    d=pd.read_csv(W+f'real_{line}.tsv.gz',sep='\t'); d=d[(d.phased_alt>=4)&(d.state!='0+0')]
    d['tot']=(d.maj+d.mnr).clip(upper=7); d['both']=(d.alt_oth>=2)
    d['minor_frac_alt']=d.alt_oth/(d.alt_own+d.alt_oth)
    t=d.groupby('tot').agg(n=('both','size'),f_both=('both','mean'))
    b=d[d.both]
    print(line,'f_both by totalCN:',' '.join(f'{i}:{r.f_both:.3f}({r.n})' for i,r in t.iterrows() if r.n>=100),
          '| among both: median alt share on other HP',round(b.minor_frac_alt.median(),2),'otherps>0',round((b.n_otherps>0).mean(),2),'vs all',round((d.n_otherps>0).mean(),2),
          '| LOH(mnr=0) f_both',round(d[d.mnr==0].both.mean(),3))
