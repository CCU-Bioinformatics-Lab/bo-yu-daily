"""Real ONT cell lines (2026-12-12): share of truth SNVs that have >=1 spanning-read pair (>=8 reads, <=30 kb, from
autoexp 20261211b explore_1), share of those whose pair is tree-consistent (not 11+10+01 each >=2 reads), and share with
a 10 or 01 class (>=2 reads). Split by Wakhan rank-1 copy-number state (major/minor, not by HP).
usage: python3 pairs_by_cn.py > by_cn.tsv"""
import gzip,csv,glob,collections,numpy as np,pandas as pd
P='/bip8_disk/boyu114/autoexp_20261211b_data/explore_1/pairs'; R='/bip8_disk/boyu114/autoexp_20261210_data/real/bulk'
SOL={'H2009':'2.39_0.97_0.86','H1437':'2.87_1.0_0.83','HCC1954':'4.59_0.99_0.91','HCC1937':'4.29_0.95_0.75'}
def seg(fn): return pd.read_csv(fn,sep='\t',comment='#',header=None,usecols=[0,1,2,4],names=['chrom','start','end','cn'])
def lookup(d,s):
    out=np.full(len(d),np.nan)
    for c,g in d.groupby('chrom'):
        t=s[s.chrom==c].sort_values('start')
        if len(t)==0: continue
        i=np.searchsorted(t.start.values,g.pos.values,side='right')-1; ii=np.clip(i,0,None)
        ok=(i>=0)&(t.end.values[ii]>=g.pos.values); v=np.round(t.cn.values[ii]).astype(float); v[~ok]=np.nan
        out[d.index.get_indexer(g.index)]=v
    return out
print('line\tstate\tSNVs\twith_pair\tlegal\tlegal+10/01')
for L,S in SOL.items():
    C=f'/bip8_disk/boyu114/autoexp_20261211b_data/explore_1/castle/castle_benchmarks/wakhan/wakhan_{L}/wakhan/{S}/bed_output/'
    d=pd.read_csv(f'{R}/{L}.snv.tsv.gz',sep='\t',usecols=['chrom','pos'])
    a=lookup(d,seg(glob.glob(C+'*_copynumbers_segments_HP_1.bed')[0])); b=lookup(d,seg(glob.glob(C+'*_copynumbers_segments_HP_2.bed')[0]))
    st={}
    for (c,p),x,y in zip(zip(d.chrom,d.pos),a,b):
        if np.isnan(x) or np.isnan(y): k='NA'
        else:
            M,m=int(max(x,y)),int(min(x,y)); k='1+1' if (M,m)==(1,1) else ('2+2(WGD-like 1+1)' if (M,m)==(2,2) and L in('HCC1954','HCC1937') else 'other')
        st[(c,str(p))]=k
    anyp,legal,inf=set(),set(),set()
    for r in csv.DictReader(gzip.open(f'{P}/{L}.pairs.tsv.gz','rt'),delimiter='\t'):
        n=[int(r[k]) for k in ('N11','N10','N01','N00')]
        if sum(n)<8: continue
        a2=(r['chrom'],r['pos1']); b2=(r['chrom'],r['pos2']); anyp|={a2,b2}
        c=[x>=2 for x in n[:3]]
        if all(c): continue
        legal|={a2,b2}
        if c[1] or c[2]: inf|={a2,b2}
    cnt=collections.Counter(st.values())
    for k in ['1+1','2+2(WGD-like 1+1)','other','NA']:
        if not cnt[k]: continue
        S_=[s for s,v in st.items() if v==k]; n=len(S_)
        f=lambda X: f'{sum(1 for s in S_ if s in X)/n:.1%}'
        print(f'{L}\t{k}\t{n}\t{f(anyp)}\t{f(legal)}\t{f(inf)}')
