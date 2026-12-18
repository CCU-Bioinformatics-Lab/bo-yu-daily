"""Topology from B1: at the chosen K take the tree shape with the highest posterior (evidence x prior share, two seeds averaged), clusters = its best CCFs;
right = K right and parents identical to the true tree after sorting by CCF (invisible clones collapsed). Control: always a chain. env KF = which K file to take K from (default b1). usage: python3 topo.py <set> [-v]"""
import sys,os,csv,collections,numpy as np
sys.path.insert(0,'/bip8_disk/boyu114/main_work/autoexp/20261218/b1');from load import *
st=sys.argv[1];KF=os.environ.get('KF','b1');O=f'/bip8_disk/boyu114/autoexp_20261218_data/b1_out/{st}/';T=collections.defaultdict(lambda:[0]*5);bad=[]
def canon(f,par):
    o=sorted(range(len(f)),key=lambda i:(-f[i],i!=0));q={x:i for i,x in enumerate(o)};return tuple(-1 if par[x]<0 else q[par[x]] for x in o)
def trueT(tr,keep):
    f={c:x for c,p,x in tr};pa={c:p for c,p,x in tr};k=sorted(keep,key=lambda c:-f[c])
    def up(c):
        c=pa[c]
        while c!='root' and c not in keep:c=pa[c]
        return -1 if c=='root' else k.index(c)
    return tuple(up(c) for c in k),[f[c] for c in k]
cal=[];J=[]
for F in sorted(os.listdir(O+'r0'),key=lambda x:int(x[:-4]) if x.endswith('.out') else 0):
    if not F.endswith('.out'):continue
    s=int(F[:-4])
    if not os.path.exists(f'{O}r1/{F}') or not os.path.exists(f'{B}{st}/s{s}/k_{KF}.txt'):continue
    k=int(open(f'{B}{st}/s{s}/k_{KF}.txt').read());R=[]
    for r in('r0','r1'):
        for i,l in enumerate(open(f'{O}{r}/{F}')):
            x=l.split()
            if int(x[0])!=k:continue
            par=[-1] if k==1 else [int(v) for v in l.split('|')[1].split()];R.append((i,float(x[2])+np.log(float(x[1])),float(l.split('best')[1].split()[0]) if k>1 else 0,[float(v.split(':')[0]) for v in x[4:4+k]],par))
    e=collections.defaultdict(list);[e[q[0]].append(q) for q in R];sc={i:np.logaddexp.reduce([q[1] for q in v]) for i,v in e.items()};b=max(sc,key=sc.get);pp=np.exp(sc[b]-np.logaddexp.reduce(list(sc.values())));q=max(e[b],key=lambda q:q[2]);est=canon(q[3],q[4])
    ids,a,n,h,o,P=load(st,s);t,tr=truth(st,s,ids);K5,Ka,c=ktrue(a,t);keep={x for x in c if c[x]>=5} if k==K5 else set(c);v=T[K5];v[0]+=1
    pk=[float(x) for x in open(f'{B}{st}/s{s}/b1_post.tsv').read().split()][k-1];J.append((pk*pp,0,s,K5,k,pk));
    if k not in(K5,Ka):continue
    tt,tf=trueT(tr,keep);v[1]+=1;good=est==tt;v[2]+=good;v[3]+=tt==tuple(range(-1,k-1));v[4]+=k>2;cal.append((pp,good));J[-1]=(pk*pp,int(good),s,K5,k,pk)
    if not good:bad.append((s,k,'est',est,'true',tt,'post %.2f'%pp,'ccf',tf,'est ccf',sorted(q[3],reverse=True)))
print(st,'K: trees, K right, K+topology right, chain control, K right with K>=3')
for k in sorted(T):print(' ',k,*T[k])
print('  all',*np.sum(list(T.values()),0));cal=np.array(cal,float)
for lo,hi in((0,.6),(.6,.8),(.8,.95),(.95,1.01)):
    m=(cal[:,0]>=lo)&(cal[:,0]<hi);print(f'  tree posterior {lo}-{hi}: right {int(cal[m,1].sum())}/{m.sum()}')
if '-v' in sys.argv:[print('  ',*x) for x in bad]
print('joint confidence = P(K) x P(tree | K), ALL trees: count+topology right / trees; K right not required')
for lo,hi in((0,.5),(.5,.7),(.7,.8),(.8,.9),(.9,1.01)):
    q=[x for x in J if lo<=x[0]<hi];print(f'  {lo}-{hi}: {sum(x[1] for x in q)}/{len(q)}  mean confidence {np.mean([x[0] for x in q]) if q else 0:.2f}  wrong: {[(x[2],x[3],x[4]) for x in q if not x[1]] if lo>=.7 else ""}')
