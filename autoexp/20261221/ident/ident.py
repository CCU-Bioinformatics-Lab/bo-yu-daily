#!/usr/bin/env python3
"""Oracle identifiability: per tree-draw, is every pair of clones (>=5 SNVs) separable?
LR = 2[max lik separate CCFs (true relation for pair reads) - max lik shared CCF (same-clone pair model)],
null = parametric bootstrap at shared CCF (NB reps), separable if LR > 99th pct of null.
Usage: ident.py SET SEED DRAW OUT"""
import sys, numpy as np, pandas as pd
from scipy.stats import binom
SETS='/bip8_disk/boyu114/autoexp_20261221_data/sets'
SETTSV='/bip8_disk/boyu114/main_work/autoexp/20261221/sets'
NB=199; G=np.linspace(0,1,201)
ERR={'ont':(0.016,0.003),'hifi':(0.004,0.0016)}
FLOOR=1e-4

def main(st,seed,draw,out):
    rng=np.random.default_rng(int(seed[1:])*10+int(draw[1:]))
    meta=pd.read_csv(f'{SETTSV}/{st}.tsv',sep='\t',dtype=str); meta=meta.apply(lambda c:c.str.strip('\r'))
    meta.columns=[c.strip('\r') for c in meta.columns]
    plat=meta.loc[meta.seed==seed[1:],'platform'].iloc[0]
    e10,e01=ERR[plat]   # alt->ref, ref->alt
    d=f'{SETS}/{st}/{seed}/{draw}'
    dh=pd.read_csv(f'{d}/in/data_hp.tsv',sep='\t')
    tr=pd.read_csv(f'{d}/in/truth.tsv',sep='\t',dtype={'clone':str})
    tt=pd.read_csv(f'{d}/in/truth_tree.tsv',sep='\t',dtype={'clone':str,'parent':str})
    ds=pd.read_csv(f'{d}/work/sim/diplosim.tsv',sep='\t',usecols=['VAR_POS','CN_A','CN_B','MUT_CN'])
    ds['mutation_id']='m'+ds.VAR_POS.astype(str)
    df=dh.merge(tr[['mutation_id','clone']],on='mutation_id').merge(ds,on='mutation_id')
    df=df[df.clone!='0']
    hp1=df.snv_hp=='HP1'; hp2=df.snv_hp=='HP2'
    df=df[hp1|hp2].copy()
    h1=df.snv_hp=='HP1'
    df['a']=np.where(h1,df.alt_hp1,df.alt_hp2); df['n']=np.where(h1,df.alt_hp1+df.ref_hp1,df.alt_hp2+df.ref_hp2)
    df['kf']=np.where(h1,df.CN_A,df.CN_B)
    df=df[df.a>=1]
    ccf=dict(zip(tt.clone,tt.true_ccf)); par=dict(zip(tt.clone,tt.parent))
    df['m']=[1.0 if ccf[c]<1 else max(1.0,float(mc)) for c,mc in zip(df.clone,df.MUT_CN)]
    pur=float(df.tumour_content.iloc[0])
    df['den']=pur*df.kf+1-pur
    cnt=df.clone.value_counts(); clones=[c for c in cnt.index if cnt[c]>=5]
    def anc(x):
        s=[];
        while x in par and par[x]!='root': x=par[x]; s.append(x)
        return s
    snvhp=dict(zip(df.mutation_id,df.snv_hp)); clof=dict(zip(df.mutation_id,df.clone)); kfd=dict(zip(df.mutation_id,df.kf))
    pr=pd.read_csv(f'{d}/in/pairs.tsv',sep='\t')
    pr=pr[pr.mutation_i.isin(snvhp)&pr.mutation_j.isin(snvhp)]
    pr=pr[(pr.hap==pr.mutation_i.map(snvhp))&(pr.hap==pr.mutation_j.map(snvhp))]
    pr=pr[(pr.mutation_i.map(kfd)-1).abs().le(0.05)&(pr.mutation_j.map(kfd)-1).abs().le(0.05)]
    pr['ci']=pr.mutation_i.map(clof); pr['cj']=pr.mutation_j.map(clof)
    def obs(t11,t10,t01,t00):
        # true pattern probs -> observed with per-site errors
        def f(x,y):  # P(obs x | true y) per site
            return {(1,1):1-e10,(0,1):e10,(1,0):e01,(0,0):1-e01}[(x,y)]
        T={(1,1):t11,(1,0):t10,(0,1):t01,(0,0):t00}
        P=[]
        for o in [(1,1),(1,0),(0,1),(0,0)]:
            P.append(sum(T[t]*f(o[0],t[0])*f(o[1],t[1]) for t in T))
        return [np.maximum(p,FLOOR) for p in P]
    def pobs(p): p=np.clip(p,0,1); return p*(1-e10)+(1-p)*e01
    # mixture/ccf for pair reads: kf=1
    q=pur*G  # grid of carrier fraction among own-HP reads at kf=1
    rows=[]
    pairres=[]
    for ia in range(len(clones)):
        for ib in range(ia+1,len(clones)):
            A,B=clones[ia],clones[ib]
            if A in anc(B): rel='nest'; X,Y=A,B   # X ancestor
            elif B in anc(A): rel='nest'; X,Y=B,A
            else: rel='sib'; X,Y=A,B
            sx=df[df.clone==X]; sy=df[df.clone==Y]
            # pair reads oriented as (X site, Y site)
            p1=pr[(pr.ci==X)&(pr.cj==Y)]; p2=pr[(pr.ci==Y)&(pr.cj==X)]
            N=np.array([p1.n11.sum()+p2.n11.sum(), p1.n10.sum()+p2.n01.sum(), p1.n01.sum()+p2.n10.sum(), p1.n00.sum()+p2.n00.sum()],float)
            # matrices over grid
            px=pobs(pur*G[None,:]*sx.m.values[:,None]/sx.den.values[:,None])
            py=pobs(pur*G[None,:]*sy.m.values[:,None]/sy.den.values[:,None])
            lpx=np.log(px); l1px=np.log1p(-px); lpy=np.log(py); l1py=np.log1p(-py)
            nx=sx.n.values; ny=sy.n.values
            Pnull=np.log(np.array(obs(q,0*q,0*q,1-q)))  # 4 x grid
            QX=q[:,None]; QY=q[None,:]
            if rel=='nest':
                feas=QX>=QY-1e-12
                Palt=obs(QY+0*QX,QX-QY,0*QX+0*QY,1-QX+0*QY)
            else:
                feas=QX+QY<=pur+1e-12
                Palt=obs(0*QX*QY,QX+0*QY,QY+0*QX,1-QX-QY)
            Palt=np.log(np.array([np.where(feas,np.maximum(p,FLOOR),FLOOR) for p in Palt]))
            def lr(ax,ay,Nv):
                LX=ax@lpx+(nx-ax)@l1px; LY=ay@lpy+(ny-ay)@l1py
                l0=LX+LY+Nv@Pnull; i0=np.argmax(l0)
                L2=LX[:,None]+LY[None,:]+np.tensordot(Nv,Palt,1)
                L2=np.where(feas,L2,-np.inf)
                return 2*(L2.max()-l0[i0]), i0
            stat,i0=lr(sx.a.values,sy.a.values,N)
            c0=G[i0]
            # bootstrap under shared ccf c0
            pxs=px[:,i0]; pys=py[:,i0]; pn=np.exp(Pnull[:,i0]); pn=pn/pn.sum(); tot=int(N.sum())
            null=np.empty(NB)
            for b in range(NB):
                ax=rng.binomial(nx,pxs); ay=rng.binomial(ny,pys)
                Nv=rng.multinomial(tot,pn).astype(float) if tot>0 else N*0
                null[b]=lr(ax,ay,Nv)[0]
            thr=np.quantile(null,0.99)
            pairres.append(dict(A=A,B=B,rel=rel,ccfA=ccf[A],ccfB=ccf[B],gap=abs(ccf[A]-ccf[B]),nA=len(sx),nB=len(sy),pair_reads=tot,LR=stat,thr=thr,sep=stat>thr,margin=stat-thr))
    P=pd.DataFrame(pairres)
    P.insert(0,'draw',draw); P.insert(0,'seed',seed); P.insert(0,'set',st)
    P.to_csv(out+'.pairs.tsv',sep='\t',index=False)
    if len(P):
        cl=P.loc[P.margin.idxmin()]
        nns=int((~P.sep).sum())
        r=[st,seed,draw,plat,len(clones),len(P),nns,'yes' if nns==0 else 'no',f'{cl.A}/{cl.B}',f'{cl.gap:.4f}',f'{cl.LR:.3f}',f'{cl.thr:.3f}']
    else:
        r=[st,seed,draw,plat,len(clones),0,0,'yes','NA','NA','NA','NA']
    open(out+'.tree.tsv','w').write('\t'.join(map(str,r))+'\n')
if __name__=='__main__': main(*sys.argv[1:5])
