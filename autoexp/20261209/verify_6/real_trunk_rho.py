"""Real 1+1 trunk rho (own HP depth >=15, clusters with rate > 0.9) for different stage-1 clusterings.
Also: per-cluster rho_h, tail sensitivity, how many SNVs move into trunk between rho settings."""
import csv, re, sys, os
import numpy as np
B='autoexp/20261209'; R='/bip8_disk/boyu114/autoexp_20261208b_data'; V=f'{B}/verify_6/real'
def est(a,d):
    a,d=np.asarray(a,float),np.asarray(d,float); p=min(a.sum()/d.sum(),0.9995)
    return max(((a-d*p)**2/(d*p*(1-p))).mean()-1,0)/(d.mean()-1), p
def load(name):
    out={}
    for r in csv.DictReader(open(f'{R}/{name}_real/data_hp.tsv'),delimiter='\t'):
        if r['snv_hp'] not in ('HP1','HP2'): continue
        h=r['snv_hp'][-1]; o='1' if h=='2' else '2'
        if abs(float(r['cn_hp'+h])-1)>0.05 or abs(float(r['cn_hp'+o])-1)>0.05: continue
        a=int(r['alt_hp'+h]); d=a+int(r['ref_hp'+h])
        if d>=15: out[r['mutation_id']]=(a,d)
    return out
for name in ('hg008','hcc1395'):
    X=load(name); print(f'== {name}: 1+1 depth>=15 SNVs {len(X)}')
    runs=[('orig_s1(0.03)',f'{B}/run_try13_real/{name}_s1')]+[(t,f'{V}/{name}_{t}') for t in ('bin','r0.008','r0.01','r0.014','r0.02','r0.021','r0.03')]
    trunks={}
    for lab,pre in runs:
        if not os.path.exists(pre+'.precluster.tsv'): print(' ',lab,'missing'); continue
        rates=[float(x) for x in re.search(r'haplotype VAF \[([^\]]*)\]',open(pre+'.log').read()).group(1).split(',')]
        cl={r['mutation_id']:r['cluster_id'] for r in csv.DictReader(open(pre+'.precluster.tsv'),delimiter='\t')}
        tc={str(i) for i,r in enumerate(rates) if r>0.9}
        ids=[m for m in X if cl.get(m) in tc]; trunks[lab]=set(ids)
        a=[X[m][0] for m in ids]; d=[X[m][1] for m in ids]
        rho,p=est(a,d)
        per=[]
        for i,r in enumerate(rates):
            jj=[m for m in X if cl.get(m)==str(i)]
            if len(jj)>=30: per.append(f'{r:.3f}:n{len(jj)} rho_h {est([X[m][0] for m in jj],[X[m][1] for m in jj])[0]:.4f}')
        # tail sensitivity: drop top 1%,2% |z|
        a_,d_=np.array(a,float),np.array(d,float); z=(a_-d_*p)/np.sqrt(d_*p*(1-p)); o=np.argsort(-z**2)
        t=[f'{est(a_[o[int(f*len(a_)):]],d_[o[int(f*len(a_)):]])[0]:.4f}' for f in (0.01,0.02)]
        # high-only (hVAF of trunk restricted to clusters >0.95)
        print(f'  {lab}: rates {rates}; trunk 1+1 n {len(ids)} p {p:.4f} rho {rho:.4f}; drop1%/2% {t}; per-cluster [{"; ".join(per)}]')
    # bootstrap CI for orig
    if 'orig_s1(0.03)' in trunks:
        ids=list(trunks['orig_s1(0.03)']); a=np.array([X[m][0] for m in ids],float); d=np.array([X[m][1] for m in ids],float)
        rng=np.random.default_rng(1); bs=[est(a[k],d[k])[0] for k in (rng.integers(0,len(a),len(a)) for _ in range(500))]
        print(f'  bootstrap 95% CI orig trunk rho: {np.quantile(bs,0.025):.4f}-{np.quantile(bs,0.975):.4f}')
    # SNVs in trunk at 0.03 but not at 0.01: their hVAF
    if 'r0.01' in trunks and 'r0.03' in trunks:
        extra=trunks['r0.03']-trunks['r0.01']
        if extra:
            a=sum(X[m][0] for m in extra); d=sum(X[m][1] for m in extra); print(f'  in trunk at 0.03 but not 0.01: n {len(extra)} pooled hVAF {a/d:.3f}')
