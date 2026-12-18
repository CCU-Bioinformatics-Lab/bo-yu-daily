"""Why does a strong false split happen? Refit at K_true and K_true+1, list SNVs that move to the new small group and the pairs whose likelihood gains most.
usage: M6_PAR=... python3 why_split.py <W> <K_true>"""
import sys,csv,numpy as np
from scipy.special import logsumexp
sys.path.insert(0,'/bip8_disk/boyu114/main_work/autoexp/20261218/real11');import m6c as m
A=m.A;W=sys.argv[1];K0=int(sys.argv[2]);ids,a,n,pairs=A.load(W);P=np.array(pairs,float).reshape(-1,6)
st=A.Struct(len(a),P[:,0].astype(int),P[:,1].astype(int));d=A.Data(a,n,P[:,2:],st);rng=np.random.default_rng(1);eps=m.EA
tc={r['mutation_id']:(r['clone'],float(r['true_ccf'])) for r in csv.DictReader(open(W+'/in/truth.tsv'),delimiter='\t')}
f=m.em(d,[-1],eps,c=[1.],w=[1.])
while len(f.par)<K0: f=A.fit_next(d,f,eps,rng)
g=A.fit_next(d,f,eps,rng);print(W.split('sets/')[1],'T',round(2*(g.F-f.F),1),'K0 c',np.round(f.c,3),'w',np.round(f.w,3),f.par,'| K1 c',np.round(g.c,3),'w',np.round(g.w,3),g.par)
def pl(F):
    K=len(F.par);L=logsumexp(m.psi(d,F.c,A.anc(F.par),eps),0);J=(F.R[st.pi][:,:,None]*F.R[st.pj][:,None,:]).reshape(len(st.pi),-1);return (J*L).sum(1),F.R.argmax(1)
def vl(F):
    U=A.unary(d,F.c,F.w);return (F.R*U).sum(1)
p0,z0=pl(f);p1,z1=pl(g);D=p1-p0;v=vl(g)-vl(f);print('gain (posterior mean): pair terms',round(D.sum(),1),'VAF terms (with sizes)',round(v.sum(),1))
for o in np.argsort(-D)[:8]:
    i,j=st.pi[o],st.pj[o];print('  pair gain',round(D[o],1),'n11 n10 n01 n00',d.cnt[o].astype(int),'true',tc[ids[i]],tc[ids[j]],'fit K0',z0[i],z0[j],'K1',z1[i],z1[j],'a/n',int(a[i]),int(n[i]),int(a[j]),int(n[j]))
for k in range(len(g.c)):
    q=[tc[ids[i]][0] for i in range(len(ids)) if z1[i]==k];print('  K1 group',k,'ccf',round(g.c[k],3),'n',len(q),{x:q.count(x) for x in set(q)})
