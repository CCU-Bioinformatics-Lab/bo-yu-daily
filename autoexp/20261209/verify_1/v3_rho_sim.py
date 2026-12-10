import numpy as np, csv
rng=np.random.default_rng(7)
def est(x,d):
    m=d>=20; x,d=x[m],d[m]; p=x.sum()/d.sum(); z=(x-d*p)/np.sqrt(d*p*(1-p)); k=np.abs(z)<5
    f=lambda mm:((z[mm]**2).mean()-1)/(d[mm].mean()-1)
    return f(np.ones_like(k)), f(k)
def bb(d,rho,p=0.5):
    q=rng.beta(p*(1-rho)/rho,(1-p)*(1-rho)/rho,len(d)) if rho>0 else np.full(len(d),p)
    return rng.binomial(d,q)
# empirical depth from the noaf file
D='/bip8_disk/boyu114/autoexp_20261209_data/'
a=np.loadtxt(D+'hcc1395_normal_het_noaf.tsv',skiprows=1,dtype=int); dep=a[:,0]+a[:,1]; af=a[:,1]/np.maximum(dep,1)
m=dep>=20; print('real: depth>=20 n',m.sum(),'mean depth %.1f'%dep[m].mean(),'median',np.median(dep[m]))
for lo,hi in ((0,0.1),(0.1,0.2),(0.2,0.3),(0.3,0.7),(0.7,0.8),(0.8,0.9),(0.9,1.01)):
    print('  real AF [%.1f,%.1f) frac %.4f'%(lo,hi,((af>=lo)&(af<hi)&m).sum()/m.sum()))
print('real min AF among depth>=20: %.3f, min alt %d'%(af[m].min(), a[m,1].min()))
N=400000
for name,dgen in (('Pois29',lambda:rng.poisson(29,N)),('Pois48',lambda:rng.poisson(48,N)),('emp',lambda:rng.choice(dep[m],N))):
  for rho in (0,0.005,0.008,0.01,0.02):
    d=dgen(); x=bb(d,rho); fa=x/np.maximum(d,1); keep=(fa>=0.3)&(fa<=0.7)
    e0=est(x,d); e1=est(x[keep],d[keep])
    tail=((fa<0.2)|(fa>0.8))[d>=20].mean()
    print(f'{name} rho {rho}: nofilter {e0[0]:.4f}/{e0[1]:.4f}  AF0.3-0.7 {e1[0]:.4f}/{e1[1]:.4f}  kept {keep[d>=20].mean():.3f} tailfrac(<.2|>.8) {tail:.4f}')
print('--- caller-truncation scenario (emp depth): drop AF outside [c,1-c] before estimation')
for rho in (0.008,0.01,0.012):
  d=rng.choice(dep[m],N); x=bb(d,rho); fa=x/d
  print(f'rho {rho}: '+'  '.join(f'c={c}: {est(x[(fa>=c)&(fa<=1-c)],d[(fa>=c)&(fa<=1-c)])[1]:.4f}' for c in (0.05,0.1,0.15,0.2)))
