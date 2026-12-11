"""Peak position of the hVAF density on the SNV's own HP (Gaussian KDE, bw 0.02) for each window m/c, real; vs expected m/c.
Only states with >=300 SNVs on that side and own-HP depth>=15."""
import pandas as pd, numpy as np
W='/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/work/'
g=np.linspace(0.02,1.0,491)
def peak(h,lo,hi):
    m=(g>lo)&(g<=hi); 
    k=np.exp(-0.5*((g[m][:,None]-h[None,:])/0.02)**2).sum(1)
    return g[m][k.argmax()], k.max()/len(h)
for line in ['H1437','H2009','HCC1395','HCC1937','HCC1954']:
    d=pd.read_csv(W+f'real_{line}.tsv.gz',sep='\t'); d=d[(d.dep_own>=15)&(d.alt_own>=2)&(d.c_own>=2)]
    for (st,c),q in d.groupby(['state','c_own']):
        if len(q)<300: continue
        h=q.hvaf.values
        s=' '.join(f'm{m}:{peak(h,(m-.5)/c,min((m+.5)/c,1.0))[0]:.2f}(exp {m/c:.2f})' for m in range(1,c+1))
        print(f'{line}\t{st}\tc={c}\tn={len(q)}\t{s}')
