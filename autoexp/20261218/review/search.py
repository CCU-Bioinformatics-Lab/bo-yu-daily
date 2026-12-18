"""Is a missed clone a SEARCH failure? T(K->K+1) at the point M6c stopped, with M6c's own starts and with the residual starts of m6d added. usage: M6_PAR=.. python3 search.py <W> <K stop>"""
import sys,numpy as np,os
os.environ['M6D_OFF']='size'
sys.path.insert(0,'autoexp/20261218/real11');import m6d as x
A=x.A;m=x.m;W=sys.argv[1];K=int(sys.argv[2]);ids,a,n,pairs=A.load(W);P=np.array(pairs,float).reshape(-1,6);st=A.Struct(len(a),P[:,0].astype(int),P[:,1].astype(int));d=A.Data(a,n,P[:,2:],st);new=A.split_cands
for lab,sc in (('M6c starts',x._sc),('+ residual starts',new)):
  A.split_cands=sc;rng=np.random.default_rng(A.SEED);f=A.em(d,[-1],m.EA,c=[1.],w=[1.])
  while len(f.par)<K: f=A.fit_next(d,f,m.EA,rng)
  g=A.fit_next(d,f,m.EA,rng);print(W.split('sets/')[1],lab,'T',round(2*(g.F-f.F),2),np.round(g.c,3),np.round(g.w,3),flush=True)
