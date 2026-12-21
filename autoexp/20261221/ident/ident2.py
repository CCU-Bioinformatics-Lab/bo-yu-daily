#!/usr/bin/env python3
"""UNLABELLED oracle identifiability (follow-up to ident.py).
For each clone pair (A,B) with >=5 SNVs: pool SNVs, fit (i) one shared CCF, (ii) 2-component mixture
(free weight, 2 CCFs; starts: true CCFs + 3 data-driven + degenerate). Likelihood = own-HP binomial
(mean CN kf, m=1 subclonal / MUT_CN clonal, platform error) + pair-read terms between pooled SNVs
(kf within 0.05 of 1, same HP) marginalised over the 4 label combos (composite likelihood):
same component -> same-clone pattern model; different -> true relation of A,B (comp1 = ancestor/A).
LR = 2(ll_mix - ll_one); null = NB parametric bootstrap from fitted one-CCF model, refit same way.
Usage: ident2.py SET SEED DRAW OUT"""
import sys, numpy as np, pandas as pd
from scipy.optimize import minimize, minimize_scalar
from scipy.special import logsumexp
SETS='/bip8_disk/boyu114/autoexp_20261221_data/sets'
SETTSV='/bip8_disk/boyu114/main_work/autoexp/20261221/sets'
NB=199; ERR={'ont':(0.016,0.003),'hifi':(0.004,0.0016)}; FLOOR=1e-4; EPS=1e-9

def load(st,seed,draw):
    meta=pd.read_csv(f'{SETTSV}/{st}.tsv',sep='\t',dtype=str); meta.columns=[c.strip('\r') for c in meta.columns]
    meta=meta.apply(lambda c:c.str.strip('\r'))
    plat=meta.loc[meta.seed==seed[1:],'platform'].iloc[0]
    d=f'{SETS}/{st}/{seed}/{draw}'
    dh=pd.read_csv(f'{d}/in/data_hp.tsv',sep='\t')
    tr=pd.read_csv(f'{d}/in/truth.tsv',sep='\t',dtype={'clone':str})
    tt=pd.read_csv(f'{d}/in/truth_tree.tsv',sep='\t',dtype={'clone':str,'parent':str})
    ds=pd.read_csv(f'{d}/work/sim/diplosim.tsv',sep='\t',usecols=['VAR_POS','CN_A','CN_B','MUT_CN'])
    ds['mutation_id']='m'+ds.VAR_POS.astype(str)
    df=dh.merge(tr[['mutation_id','clone']],on='mutation_id').merge(ds,on='mutation_id')
    df=df[(df.clone!='0')&df.snv_hp.isin(['HP1','HP2'])].copy()
    h1=df.snv_hp=='HP1'
    df['a']=np.where(h1,df.alt_hp1,df.alt_hp2); df['n']=np.where(h1,df.alt_hp1+df.ref_hp1,df.alt_hp2+df.ref_hp2)
    df['kf']=np.where(h1,df.CN_A,df.CN_B); df=df[df.a>=1].copy()
    ccf=dict(zip(tt.clone,tt.true_ccf)); par=dict(zip(tt.clone,tt.parent))
    df['m']=[1.0 if ccf[c]<1 else max(1.0,float(mc)) for c,mc in zip(df.clone,df.MUT_CN)]
    pur=float(df.tumour_content.iloc[0]); df['den']=pur*df.kf+1-pur
    pr=pd.read_csv(f'{d}/in/pairs.tsv',sep='\t')
    hp=dict(zip(df.mutation_id,df.snv_hp)); kf=dict(zip(df.mutation_id,df.kf))
    pr=pr[pr.mutation_i.isin(hp)&pr.mutation_j.isin(hp)]
    pr=pr[(pr.hap==pr.mutation_i.map(hp))&(pr.hap==pr.mutation_j.map(hp))]
    pr=pr[(pr.mutation_i.map(kf)-1).abs().le(0.05)&(pr.mutation_j.map(kf)-1).abs().le(0.05)]
    return plat,df,pr,ccf,par,pur

def main(st,seed,draw,out):
    rng=np.random.default_rng(int(seed[1:])*10+int(draw[1:])+7)
    plat,df,pr,ccf,par,pur=load(st,seed,draw)
    e10,e01=ERR[plat]
    F=np.array([[1-e01,e01],[e10,1-e10]])  # F[true,obs]
    def obsP(T):  # T: dict pattern->array of true probs (patterns order 11,10,01,00) -> 4 x ... observed
        pats=[(1,1),(1,0),(0,1),(0,0)]
        out=[sum(T[k]*F[t[0],o[0]]*F[t[1],o[1]] for k,t in enumerate(pats)) for o in pats]
        return np.log(np.maximum(np.array(out),FLOOR))
    def pobs(p): p=np.clip(p,0,1); return np.clip(p*(1-e10)+(1-p)*e01,EPS,1-EPS)
    cnt=df.clone.value_counts(); clones=[c for c in cnt.index if cnt[c]>=5]
    def anc(x):
        s=[]
        while x in par and par[x]!='root': x=par[x]; s.append(x)
        return s
    res=[]
    for ia in range(len(clones)):
        for ib in range(ia+1,len(clones)):
            A,B=clones[ia],clones[ib]
            if A in anc(B): rel,X,Y='nest',A,B
            elif B in anc(A): rel,X,Y='nest',B,A
            else: rel,X,Y='sib',A,B
            S=df[df.clone.isin([X,Y])].reset_index(drop=True)
            idx={m:i for i,m in enumerate(S.mutation_id)}
            P=pr[pr.mutation_i.isin(idx)&pr.mutation_j.isin(idx)]
            I=P.mutation_i.map(idx).values; J=P.mutation_j.map(idx).values
            Np=P[['n11','n10','n01','n00']].values.astype(float); tot=Np.sum(1).astype(int)
            n=S.n.values; mult=S.m.values/S.den.values; nS=len(S); npr=len(tot)
            G=np.linspace(0,1,201)
            PO=pobs(pur*G[None,:]*mult[:,None]); LP=np.log(PO); L1P=np.log1p(-PO)
            q=pur*G; Ps=obsP([q,0*q,0*q,1-q])            # 4 x g
            Q1=q[:,None]+0*q[None,:]; Q2=0*q[:,None]+q[None,:]
            Pr=obsP([Q2,Q1-Q2,0*Q1,1-Q1]) if rel=='nest' else obsP([0*Q1,Q1,Q2,1-Q1-Q2])  # 4 x g x g
            Pr21=Pr[[0,2,1,3]]
            gi=lambda c:int(np.clip(round(c*200),0,200))
            def fit(a,Nv):
                L=a[:,None]*LP+(n-a)[:,None]*L1P
                one=L.sum(0)+(Nv.sum(0)@Ps if npr else 0); i0=int(np.argmax(one)); l1=one[i0]
                cs=np.clip(a/np.maximum(n,1)/(pur*mult),0,1); qq=np.quantile(cs,[0.1,0.25,0.75,0.9])
                starts=[(wt,gi(ccf[X]),gi(ccf[Y])),(0.5,gi(qq[1]),gi(qq[2])),(0.5,gi(qq[0]),gi(qq[3])),(0.5,gi(G[i0]+0.1),gi(G[i0]-0.1))]
                best=-np.inf
                for w,c1,c2 in starts:
                    w=float(np.clip(w,0.01,0.99)); prev=-np.inf
                    pv=None
                    for it in range(100):
                        lw,lv=np.log(w),np.log1p(-w)
                        S1=lw+L[:,c1]; S2=lv+L[:,c2]; Z=np.logaddexp(S1,S2); r1=np.exp(S1-Z); ll=Z.sum()
                        if npr:
                            T=np.stack([2*lw+Nv@Ps[:,c1],2*lv+Nv@Ps[:,c2],lw+lv+Nv@Pr[:,c1,c2],lw+lv+Nv@Pr21[:,c1,c2]])
                            Tm=T.max(0); Zp=Tm+np.log(np.exp(T-Tm).sum(0)); R=np.exp(T-Zp); ll+=Zp.sum()
                        if ll-prev<1e-4 or pv==(round(w,4),c1,c2): prev=max(prev,ll); break
                        pv=(round(w,4),c1,c2)
                        prev=ll
                        num=r1.sum(); den=nS
                        obj=(r1@L)[:,None]+((1-r1)@L)[None,:]
                        if npr:
                            M=R@Nv  # 4 combos x 4 patterns
                            num+=2*R[0].sum()+R[2].sum()+R[3].sum(); den+=2*npr
                            obj=obj+(M[0]@Ps)[:,None]+(M[1]@Ps)[None,:]+np.tensordot(M[2],Pr,1)+np.tensordot(M[3],Pr21,1)
                        w=float(np.clip(num/den,1e-3,1-1e-3)); c1,c2=np.unravel_index(int(np.argmax(obj)),obj.shape)
                    best=max(best,prev)
                return l1,i0,max(0.0,2*(best-l1))
            wt=(S.clone==X).mean()
            a0=S.a.values; Nv=Np if npr else np.zeros((0,4))
            l1,i0,LR=fit(a0,Nv); c0=G[i0]
            ps=PO[:,i0]; pn=np.exp(Ps[:,i0]); pn=pn/pn.sum()
            null=np.empty(NB)
            for b in range(NB):
                ab=rng.binomial(n,ps)
                Nb=np.array([rng.multinomial(t,pn) for t in tot],float) if npr else np.zeros((0,4))
                null[b]=fit(ab,Nb)[2]
            thr=np.quantile(null,0.99)
            res.append(dict(set=st,seed=seed,draw=draw,A=A,B=B,rel=rel,ccfA=ccf[A],ccfB=ccf[B],gap=abs(ccf[A]-ccf[B]),
                nA=int((S.clone==A).sum()),nB=int((S.clone==B).sum()),pair_reads=int(tot.sum()),shared_ccf=round(c0,4),
                LR=LR,thr=thr,sep=LR>thr,margin=LR-thr))
    R=pd.DataFrame(res); R.to_csv(out+'.pairs.tsv',sep='\t',index=False)
    if len(R):
        cl=R.loc[R.margin.idxmin()]; nns=int((~R.sep).sum())
        r=[st,seed,draw,plat,len(clones),len(R),nns,'yes' if nns==0 else 'no',f'{cl.A}/{cl.B}',f'{cl.gap:.4f}',f'{cl.LR:.3f}',f'{cl.thr:.3f}']
    else: r=[st,seed,draw,plat,len(clones),0,0,'yes','NA','NA','NA','NA']
    open(out+'.tree.tsv','w').write('\t'.join(map(str,r))+'\n')
if __name__=='__main__': main(*sys.argv[1:5])
