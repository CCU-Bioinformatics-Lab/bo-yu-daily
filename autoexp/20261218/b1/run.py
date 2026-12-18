import sys,os,subprocess,itertools
from load import *
from multiprocessing import Pool
os.environ['OMP_NUM_THREADS']='1'
st,out,NP,NM,al,be,up=sys.argv[1:8]; KM=int(sys.argv[8]) if len(sys.argv)>8 else 5
Z=dict(np.load(os.environ['NOISE']))
def trees():
    r=[]
    for K in range(1,KM+1):
        d={}
        for p in itertools.product(range(K),repeat=K-1):
            p=(-1,)+p
            ok=True
            for i in range(1,K):
                z=i;c=0
                while z>0 and c<=K: z=p[z];c+=1
                if c>K: ok=False;break
            if not ok: continue
            def can(i): return '('+''.join(sorted(can(j) for j in range(1,K) if p[j]==i))+')'
            k=can(0); e=d.setdefault(k,[0,None]); e[0]+=1
            if e[1] is None and all(p[i]<i for i in range(1,K)): e[1]=p
        t=sum(e[0] for e in d.values())
        r+=[(K,e[0]/t,e[1]) for e in d.values()]
    return r
TR=trees()
def red(g,w):
    m=w>1e-4; return g[m],w[m]/w[m].sum()
def one(s):
    ids,a,n,h,o,P=load(st,s)
    g,w=red(Z['g'],Z['w']); g2,w2=red(Z['g2'],Z['w2'])
    L=[str(len(g))]+[f'{x} {y}' for x,y in zip(g,w)]+[str(len(g2))]+[f'{x} {y}' for x,y in zip(g2,w2)]
    for lo,hi in((-1,.011),(.011,.035),(.035,.2),(.2,1)):
        m=(g>lo)&(g<=hi); L.append(f'{(g*w)[m].sum()/w[m].sum()} {w[m].sum()}')
    L.append(str((g2*w2).sum()))
    used=np.zeros(len(a),bool); Q=[]
    if int(up):
        for p in sorted(P.tolist(),key=lambda r:-sum(r[2:])):
            i,j,A,B,C,D=p
            if used[i] or used[j] or sum(p[2:])<1: continue
            if A+B>a[i] or A+C>a[j] or C+D>n[i]-a[i] or B+D>n[j]-a[j]: continue
            used[i]=used[j]=True; Q.append(f'{A} {B} {C} {D} {a[i]} {n[i]} {a[j]} {n[j]}')
    u,c=np.unique(np.c_[a,n][~used],axis=0,return_counts=True)
    L+=[str(len(u))]+[f'{x} {y} {z}' for (x,y),z in zip(u,c)]+[str(len(Q))]+Q
    L+=[str(len(TR))]+[f'{K} {w} '+' '.join(map(str,p)) for K,w,p in TR]
    open(f'{out}/{s}.in','w').write('\n'.join(L)+'\n')
    r=subprocess.run(['/bip8_disk/boyu114/autoexp_20261218_data/bin/smc_b1',f'{out}/{s}.in',NP,NM,al,be,str(s%1000+int(os.environ.get('REP','0'))*100000),up],capture_output=True,text=True)
    open(f'{out}/{s}.out','w').write(r.stdout+r.stderr)
if __name__=='__main__':
    os.makedirs(out,exist_ok=True)
    S=sorted((int(x[1:]) for x in os.listdir(B+st) if os.path.exists(f'{B}{st}/{x}/in/pairs.tsv') and not (os.path.exists(f'{out}/{x[1:]}.out') and os.path.getsize(f'{out}/{x[1:]}.out'))),reverse=True)
    if os.environ.get('ONLY'): S=[int(x) for x in os.environ['ONLY'].split(',')]
    with Pool(int(os.environ.get('NPROC','40'))) as p: p.map(one,S,chunksize=1)
