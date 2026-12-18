import sys,os
from load import *
from collections import defaultdict
def read(fn):
    R=[]
    for l in open(fn):
        x=l.split(); K=int(x[0]); H=[(1,1,1.0)]; rw=[0]*10
        if K>1:
            if '| H' not in l: continue
            rw=[float(v) for v in l.split('| H')[0].split('best')[1].split()[1:]]
            H=[(int(a),int(b),float(p)) for a,b,p in(v.split(',') for v in l.split('| H')[1].split())]
        R.append((K,float(x[1]),float(x[2]),rw,H))
    return R
def post(RR):
    """RR: list of replicate runs (averaged evidences). returns log p(K) and expected-score per answer"""
    nT=len(RR[0]); e=np.array([np.logaddexp.reduce([R[t][2] for R in RR])-np.log(len(RR))+np.log(RR[0][t][1]) for t in range(nT)])
    K=np.array([r[0] for r in RR[0]]); p=np.exp(e-e.max()); p/=p.sum()
    pk=np.array([p[K==k].sum() for k in range(1,6)]); g=np.zeros(5)
    for R in RR:
        for t in range(nT):
            for a,b,q in R[t][4]:
                for k in {a,b}:
                    if k>=1: g[k-1]+=p[t]*q/len(RR)
    return pk,g
if __name__=='__main__':
    st=sys.argv[1]; outs=sys.argv[2].split(','); v='-v' in sys.argv
    S=sorted(int(f[:-4]) for f in os.listdir(outs[0]) if f.endswith('.out')); T=[defaultdict(lambda:[0,0,0]) for _ in 'ab']; ex=0;N=0;wrong=[]
    KO={}
    for s in S:
        RR=[read(f'{o}/{s}.out') for o in outs if os.path.exists(f'{o}/{s}.out')]
        if min(map(len,RR))<17: print('incomplete',s); continue
        pk,g=post(RR); ids,a,n,h,o,P=load(st,s);t,tr=truth(st,s,ids);k,ka,c=ktrue(a,t); ex+=g.max();N+=1;open(f'{B}{st}/s{s}/k_b1.txt','w').write(f'{g.argmax()+1}\n');open(f'{B}{st}/s{s}/b1_post.tsv','w').write('\t'.join(f'{x:.4f}' for x in pk)+'\n')
        for j,q in enumerate((pk,g)):
            x=q.argmax()+1; T[j][k][0 if x in(k,ka) else 1 if x<k else 2]+=1
        if x not in(k,ka):
            wrong.append((s,int(x)))
            if v: print(s,'true',k,ka,'got',x,'postK',np.round(pk,2),'expscore',np.round(g,2),' '.join(f'{y}<{p}:{f:.2f}:{c[y]}' for y,p,f in tr))
    print('N',N,'expected right %.1f'%ex)
    for nm,t in zip(('MAP K','score-optimal'),T): print(nm,'K:[right,under,over]',dict(sorted(t.items())),'total',np.sum(list(t.values()),0))
    print('wrong',wrong)
