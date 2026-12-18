"""Probe (upper bound only): does the mutation type (SBS context) of each SNV help tell two close clones apart?
Pair of clones (i,j) with true CCF and SNV counts of the noisy fixed trees; own-HP depths = the tree's real depths; zero-truncated binomial, read loss 1.6%.
Clone i has a fraction fi of its SNVs from a concentrated process (4 APOBEC-like groups of channels, hit with .9; background hits them with 8/96), clone j fj.
H1 true parameters vs H0 one merged clone with the mixture spectrum; Neyman-Pearson test at 5%, 4000 draws. VAF + type only (read pairs left out; they add ~0 in these trees).
Control 'same' = equal spectra must give the VAF-only power. usage: python3 oracle_sig.py"""
import csv, numpy as np
from scipy.stats import binom
D='/bip8_disk/boyu114/autoexp_20261218_data/sets/nfix/s'; E=.0158; rng=np.random.default_rng(20261218)
S={'same':(.1,.1),'mild .05/.20':(.05,.20),'medium .05/.35':(.05,.35),'strong .05/.60':(.05,.60)}
hit=lambda f: f*.9+(1-f)*8/96
T=[l.rstrip('\n').split('\t') for l in open('autoexp/20261218/need/pairs_in.tsv')]
print('tree','ci','cj','ni','nj',*S,'mild_rev','medium_rev','strong_rev',sep='\t')
for s,ci,cj,ni,nj in T:
    ci,cj,ni,nj=float(ci),float(cj),int(ni),int(nj); dep=np.array([int(r['dep']) for r in csv.DictReader(open('autoexp/20261218/sig/dep.tsv'),delimiter='\t') if r['s']==s]); N=ni+nj; w=ni/N; c0=w*ci+(1-w)*cj
    def lp(a,n,c): return binom.logpmf(a,n,c*(1-E))-np.log1p(-(1-c*(1-E))**n)
    def draw(a_c,n):
        p=a_c*(1-E); a=rng.binomial(n,p); 
        while (b:=a==0).any(): a[b]=rng.binomial(n[b],p[b] if np.ndim(p) else p)
        return a
    out=[]
    for k,(fa,fb) in [*S.items(),*((x+'r',S[x][::-1]) for x in list(S)[1:])]:
        hi,hj=hit(fa),hit(fb); h0=w*hi+(1-w)*hj; R=4000
        def llr(a,n,x): return np.logaddexp(np.log(w)+lp(a,n,ci)+np.where(x,np.log(hi),np.log1p(-hi)), np.log(1-w)+lp(a,n,cj)+np.where(x,np.log(hj),np.log1p(-hj)))-lp(a,n,c0)-np.where(x,np.log(h0),np.log1p(-h0))
        L1,L0=[],[]
        z=np.arange(N)<ni
        for _ in range(R//10):
            n=rng.choice(dep,(10,N)); L1+=list(llr(draw(np.broadcast_to(np.where(z,ci,cj),n.shape),n),n,rng.random(n.shape)<np.where(z,hi,hj)).sum(1)); L0+=list(llr(draw(np.full(n.shape,c0),n),n,rng.random(n.shape)<h0).sum(1))
        out.append(round(float(np.mean(np.array(L1)>np.quantile(L0,.95))),2))
    print(s,ci,cj,ni,nj,*out,sep='\t',flush=True)
