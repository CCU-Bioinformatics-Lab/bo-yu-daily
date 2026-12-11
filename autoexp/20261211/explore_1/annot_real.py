"""Annotate real per-SNV tables with Wakhan CN state and own-HP features. Writes work/real_<line>.tsv.gz
own HP = HP with more alt reads (phased). own_major = own HP local het depth (loc_hp*) is the larger one."""
import pandas as pd, numpy as np, sys
P='/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'
W='/big8_disk/boyu114/benchmark_data/CASTLE/castle_benchmarks/wakhan/_profiles/wakhan_ont_{}.bed'
L={'HCC1395':'H1395','H1437':'H1437','H2009':'H2009','HCC1937':'HCC1937','HCC1954':'HCC1954'}
OUT='/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/work/'
for line,wn in L.items():
    d=pd.read_csv(P+line+'.snv.tsv.gz',sep='\t')
    w=pd.read_csv(W.format(wn),sep='\t'); w.columns=['chrom','start','end','CN1','CN2','cov1','cov2']+list(w.columns[7:])
    d['CN1']=np.nan; d['CN2']=np.nan; d['wcov1']=np.nan; d['wcov2']=np.nan; d['seglen']=np.nan
    for c,g in d.groupby('chrom'):
        s=w[w.chrom==c].sort_values('start')
        if len(s)==0: continue
        i=np.searchsorted(s.start.values,g.pos.values,side='right')-1
        ok=(i>=0)&(s.end.values[np.clip(i,0,None)]>=g.pos.values)
        ii=np.clip(i,0,None)
        for col,src in (('CN1','CN1'),('CN2','CN2'),('wcov1','cov1'),('wcov2','cov2')):
            v=s[src].values[ii].astype(float); v[~ok]=np.nan; d.loc[g.index,col]=v
        v=(s.end.values-s.start.values)[ii].astype(float); v[~ok]=np.nan; d.loc[g.index,'seglen']=v
    d=d[d.CN1.notna()].copy()
    d['maj']=np.maximum(d.CN1,d.CN2).astype(int); d['mnr']=np.minimum(d.CN1,d.CN2).astype(int)
    d['state']=d.maj.astype(str)+'+'+d.mnr.astype(str)
    a1,a2,r1,r2=d.hp1_alt,d.hp2_alt,d.hp1_ref,d.hp2_ref
    d['own1']=a1>=a2
    d['alt_own']=np.where(d.own1,a1,a2); d['ref_own']=np.where(d.own1,r1,r2)
    d['alt_oth']=np.where(d.own1,a2,a1); d['ref_oth']=np.where(d.own1,r2,r1)
    d['dep_own']=d.alt_own+d.ref_own; d['dep_oth']=d.alt_oth+d.ref_oth
    d['hvaf']=d.alt_own/d.dep_own.replace(0,np.nan)
    h1=d.loc_hp1.fillna(0).astype(float); h2=d.loc_hp2.fillna(0).astype(float)
    d['loc_own']=np.where(d.own1,h1,h2); d['loc_oth']=np.where(d.own1,h2,h1)
    d['loc_ownfrac']=d.loc_own/(d.loc_own+d.loc_oth).replace(0,np.nan)
    d['own_major']=d.loc_ownfrac>0.5
    d['c_own']=np.where(d.maj==d.mnr,d.maj,np.where(d.own_major,d.maj,d.mnr))
    d['phased_alt']=a1+a2
    d.to_csv(OUT+f'real_{line}.tsv.gz',sep='\t',index=False)
    print(line,len(d),d.state.value_counts().head(8).to_dict())
