"""HCC1395: inside the merged ~0.48 cluster (rho 0.021), own-HP cn=1 SNVs: single beta-binomial (rho fitted)
vs two-component binomial mixture vs two-component BB at rho 0.0072 (germline). Also sim drop-2% |z| for comparison."""
import csv, re
import numpy as np
from scipy.special import betaln, gammaln
from scipy.optimize import minimize, minimize_scalar
B='autoexp/20261209'; R='/bip8_disk/boyu114/autoexp_20261208b_data'; V=f'{B}/verify_6/real'
def bbll(a,d,p,rho):
    if rho<=1e-7: return a*np.log(p)+(d-a)*np.log(1-p)
    al=p*(1-rho)/rho; be=(1-p)*(1-rho)/rho
    return betaln(a+al,d-a+be)-betaln(al,be)
def comb(a,d): return gammaln(d+1)-gammaln(a+1)-gammaln(d-a+1)
for only11 in (True,False):
    pre=f'{V}/hcc1395_r0.021'
    rates=[float(x) for x in re.search(r'haplotype VAF \[([^\]]*)\]',open(pre+'.log').read()).group(1).split(',')]
    k=str(min(range(len(rates)),key=lambda i:abs(rates[i]-0.48)))
    cl={r['mutation_id']:r['cluster_id'] for r in csv.DictReader(open(pre+'.precluster.tsv'),delimiter='\t')}
    A=[];Dd=[]
    for r in csv.DictReader(open(f'{R}/hcc1395_real/data_hp.tsv'),delimiter='\t'):
        if r['snv_hp'] not in ('HP1','HP2') or cl.get(r['mutation_id'])!=k: continue
        h=r['snv_hp'][-1]; o='1' if h=='2' else '2'
        if abs(float(r['cn_hp'+h])-1)>0.05: continue
        if only11 and abs(float(r['cn_hp'+o])-1)>0.05: continue
        a=int(r['alt_hp'+h]); d=a+int(r['ref_hp'+h])
        if d>=8: A.append(a); Dd.append(d)
    a=np.array(A,float); d=np.array(Dd,float); C=comb(a,d).sum()
    # single BB
    f=lambda x: -bbll(a,d,1/(1+np.exp(-x[0])),np.exp(x[1])/(1+np.exp(x[1]))).sum()
    r1=minimize(f,[0,-4],method='Nelder-Mead'); p1=1/(1+np.exp(-r1.x[0])); rho1=np.exp(r1.x[1])/(1+np.exp(r1.x[1]))
    def mix(rho):
        def g(x):
            w=1/(1+np.exp(-x[0])); pa=1/(1+np.exp(-x[1])); pb=1/(1+np.exp(-x[2]))
            return -np.logaddexp(np.log(w)+bbll(a,d,pa,rho),np.log(1-w)+bbll(a,d,pb,rho)).sum()
        best=None
        for init in ([0,0.6,-0.3],[1,0.7,-0.2],[-1,0.4,-0.4]):
            rr=minimize(g,init,method='Nelder-Mead',options={'maxiter':4000})
            if best is None or rr.fun<best.fun: best=rr
        x=best.x; return best.fun,1/(1+np.exp(-x[0])),1/(1+np.exp(-x[1])),1/(1+np.exp(-x[2]))
    m0=mix(0.0); m7=mix(0.0072)
    print(f"{'1+1' if only11 else 'own cn1'}: n {len(a)} mean depth {d.mean():.1f}")
    print(f"  single BB: p {p1:.3f} rho {rho1:.4f} -logL {r1.fun:.1f} (2 params)")
    print(f"  2-binomial mix: w {m0[1]:.2f} p {m0[2]:.3f}/{m0[3]:.3f} -logL {m0[0]:.1f} (3 params)  dBIC vs BB {2*(m0[0]-r1.fun)+np.log(len(a)):.1f}")
    print(f"  2-BB(rho .0072) mix: w {m7[1]:.2f} p {m7[2]:.3f}/{m7[3]:.3f} -logL {m7[0]:.1f}  dBIC vs BB {2*(m7[0]-r1.fun)+np.log(len(a)):.1f}  (negative favors mixture)")
