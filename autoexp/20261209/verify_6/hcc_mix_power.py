"""Power check for hcc_mix: if the 1+1 SNVs really were 29 at hVAF 0.66 + 78 at 0.435 (rho 0.006), how often would
the 2-binomial mixture beat a single BB by BIC? Uses depths ~ real (Poisson 28.5, >=8)."""
import numpy as np
from scipy.special import betaln
from scipy.optimize import minimize
def bbll(a,d,p,rho):
    if rho<=1e-7: return a*np.log(p)+(d-a)*np.log(1-p)
    al=p*(1-rho)/rho; be=(1-p)*(1-rho)/rho; return betaln(a+al,d-a+be)-betaln(al,be)
S=lambda x:1/(1+np.exp(-x))
rng=np.random.default_rng(3); wins=0; N=100
for it in range(N):
    d=np.maximum(rng.poisson(28.5,107),8).astype(float)
    p=np.r_[np.full(29,0.66),np.full(78,0.435)]; r=0.006
    q=rng.beta(p*(1-r)/r,(1-p)*(1-r)/r); a=rng.binomial(d.astype(int),q).astype(float)
    f1=minimize(lambda x:-bbll(a,d,S(x[0]),S(x[1])).sum(),[0,-4],method='Nelder-Mead').fun
    g=lambda x:-np.logaddexp(np.log(S(x[0]))+bbll(a,d,S(x[1]),0),np.log(1-S(x[0]))+bbll(a,d,S(x[2]),0)).sum()
    f2=min(minimize(g,i,method='Nelder-Mead',options={'maxiter':4000}).fun for i in ([0,0.6,-0.3],[-1,0.7,-0.2]))
    wins+= 2*(f2-f1)+np.log(107) < 0
print(f'mixture favored by BIC in {wins}/{N} simulated datasets')
