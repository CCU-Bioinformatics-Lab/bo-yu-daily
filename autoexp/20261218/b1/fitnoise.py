import sys,os
from load import *
from scipy.stats import binom
from scipy.special import gammaln
A=[];N=[];O=[];OT=[]
ex=[]
for s in sorted(int(x[1:]) for x in os.listdir(B+sys.argv[1]) if os.path.exists(f'{B}{sys.argv[1]}/{x}/in/pairs.tsv')):
    ids,a,n,h,o,P=load(sys.argv[1],s); t,tr=truth(sys.argv[1],s,ids); f=np.array([x[1] for x in t])
    m=f>0.9999; A+=list(a[m]);N+=list(n[m]);O+=list(o[m,0]);OT+=list(o[m].sum(1)*0+o[m,0]+o[m,1]);ex+=list(o[m,2:])
A=np.array(A);N=np.array(N);O=np.array(O);OT=np.array(OT);ex=np.array(ex)
g=np.r_[0,.002,.005,.01,.015,.02,.03,.04,.05,.06,.08,.1,.12,.15,np.arange(.2,.96,.05)]
def npmle(k,n,g,it=3000):
    k0,inv,c=np.unique(np.c_[k,n],axis=0,return_inverse=True,return_counts=True)
    L=binom.pmf(k0[:,:1],k0[:,1:],g[None]); w=np.ones(len(g))/len(g)
    for _ in range(it):
        r=L*w; s=r.sum(1,keepdims=True); w=(r/s*c[:,None]).sum(0)/c.sum()
    return w,(c*np.log(s[:,0])).sum()
w,l=npmle(N-A,N,g); print('alt->ref',l)
for x,y in zip(g,w): 
    if y>1e-5: print('%.3f %.5f'%(x,y))
print('mean',(w*g).sum())
g2=np.r_[0,.001,.002,.003,.005,.007,.01,.015,.02,.03,.05,.1,.2,.3,.4,.5]
w2,l=npmle(O,OT,g2);print('ref->alt');
for x,y in zip(g2,w2): 
    if y>1e-5: print('%.3f %.5f'%(x,y))
bad=(N-A)/N>.25
print('bad',bad.sum(),'depth',N[bad].mean(),N.mean(),'other alt rate',O[bad].sum()/OT[bad].sum(),O.sum()/OT.sum(),'other depth',OT[bad].mean(),OT.mean(),'unph',ex[bad].mean(0),ex.mean(0))
np.savez(sys.argv[2],g=g,w=w,g2=g2,w2=w2)
# allfit: check for nontrunk
