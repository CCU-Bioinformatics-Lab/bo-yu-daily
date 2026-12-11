"""Same-HP SNV pairs: pattern rates by CN state (both SNVs in the same state), real vs sim.
Patterns (count present if >=2 reads): cis = 11 only (no 10/01); nested = 11 + exactly one of 10/01; split = 10 & 01 without 11;
fourg = 11 & 10 & 01 (needs >=3 haplotypes on one HP; impossible for one copy).  Only pairs with >=8 reads covering both."""
import pandas as pd, numpy as np, glob
W='/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/work/'
R='/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/'
S='/bip8_disk/boyu114/autoexp_20261211_data/explore_1/sims/'
def classify(n11,n10,n01,nb):
    a,b,c=n11>=2,n10>=2,n01>=2
    return pd.DataFrame({'cis':a&~b&~c,'nested':a&(b^c),'split':~a&b&c,'fourg':a&b&c,'other':~((a&~b&~c)|(a&(b^c))|(~a&b&c)|(a&b&c))})
def table(df,label):
    df=df[df.nb>=8]
    cl=classify(df.n11.values,df.n10.values,df.n01.values,df.nb.values); cl['state']=df.state.values
    g=cl.groupby('state'); t=g.mean(); t['n']=g.size(); t=t[t.n>=100].sort_values('n',ascending=False).head(8)
    t.insert(0,'src',label); return t
out=[]
for line in ['H1437','H2009','HCC1395','HCC1937','HCC1954']:
    a=pd.read_csv(W+f'real_{line}.tsv.gz',sep='\t',usecols=['chrom','pos','state','own1','phased_alt'])
    a=a[a.phased_alt>=2]
    p=pd.read_csv(R+f'{line}.pairs.tsv.gz',sep='\t')
    p=p.merge(a.rename(columns={'pos':'pos1','state':'s1','own1':'o1'})[['chrom','pos1','s1','o1']],on=['chrom','pos1'])
    p=p.merge(a.rename(columns={'pos':'pos2','state':'s2','own1':'o2'})[['chrom','pos2','s2','o2']],on=['chrom','pos2'])
    p=p[(p.s1==p.s2)&(p.o1==p.o2)]
    df=pd.DataFrame({'n11':p.n_alt_alt,'n10':p.n_alt_ref,'n01':p.n_ref_alt,'nb':p.n_both,'state':p.s1})
    out.append(table(df,'real_'+line))
for cfg in ['H1437_wgdfalse','HCC1954_wgdtrue','HCC1937_wgdtrue']:
    fr=[]
    for d in glob.glob(S+cfg+'_s*/'):
        t=pd.read_csv(d+'diplosim.tsv',sep='\t',usecols=['VAR_POS','CN_A','CN_B','TRUE_CCF'])
        t['state']=[f'{int(max(x,y))}+{int(min(x,y))}' for x,y in zip(t.CN_A,t.CN_B)]
        pp=pd.read_csv(d+'diplosim_pairs.tsv',sep='\t')
        si=t.set_index('VAR_POS').state; cc=t.set_index('VAR_POS').TRUE_CCF
        pp['s1']=si.loc[pp.VAR_POS_I].values; pp['s2']=si.loc[pp.VAR_POS_J].values
        pp['clonal']=(cc.loc[pp.VAR_POS_I].values>=.999)&(cc.loc[pp.VAR_POS_J].values>=.999)
        fr.append(pp)
    pp=pd.concat(fr); pp=pp[pp.s1==pp.s2]
    for lab,q in (('all',pp),('clonal',pp[pp.clonal])):
        df=pd.DataFrame({'n11':q.N11,'n10':q.N10,'n01':q.N01,'nb':q.N11+q.N10+q.N01+q.N00,'state':q.s1})
        out.append(table(df,f'sim_{cfg}_{lab}'))
pd.set_option('display.width',200)
o=pd.concat(out); print(o.to_string(float_format=lambda x:f'{x:.3f}')); o.to_csv(W+'pairs_by_state.tsv',sep='\t')
