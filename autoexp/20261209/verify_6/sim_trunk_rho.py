"""hg008like sims (hp_rho 0.017, leak 0.023): 1+1 trunk rho-hat for stage-1 rho 0 (binomial), 0.011, 0.017, 0.03,
and with true trunk membership. Is rho-hat as sensitive to stage-1 rho as in real data?"""
import csv, re, os
import numpy as np
B='autoexp/20261209'; D='/bip8_disk/boyu114/autoexp_20261209_data/hg008like'
def est(a,d):
    a,d=np.asarray(a,float),np.asarray(d,float)
    if len(a)<30: return 0.0
    p=min(a.sum()/d.sum(),0.9995); return max(((a-d*p)**2/(d*p*(1-p))).mean()-1,0)/(d.mean()-1)
runs={'bin':'run_try20_binomial_c{n}','0.011':'run_try20_r0.011_c{n}','0.017':'run_try20_r0.017_c{n}','0.03':'run_try20_trunkrho_c{n}/stage1'}
for n in (3,5):
    res={k:[] for k in list(runs)+['true']}; leak={k:[] for k in runs}; miss={k:[] for k in runs}
    for s in range(951,971):
        I=f'{D}/c{n}/in{s}'
        tt=list(csv.DictReader(open(f'{I}/truth_tree.tsv'),delimiter='\t')); root=[r['clone'] for r in tt if r['parent']=='root'][0]
        clone={r['mutation_id']:r['clone'] for r in csv.DictReader(open(f'{I}/truth.tsv'),delimiter='\t')}
        X={}
        for r in csv.DictReader(open(f'{I}/data_hp.tsv'),delimiter='\t'):
            if r['snv_hp'] not in ('HP1','HP2'): continue
            h=r['snv_hp'][-1]; a=int(r['alt_hp'+h]); d=a+int(r['ref_hp'+h])
            if d>=15: X[r['mutation_id']]=(a,d)
        tr=[m for m in X if clone[m]==root]; res['true'].append(est([X[m][0] for m in tr],[X[m][1] for m in tr]))
        for k,p in runs.items():
            pre=f'{B}/{p.format(n=n)}/r_s{s}'
            rates=[float(x) for x in re.search(r'haplotype VAF \[([^\]]*)\]',open(pre+'.log').read()).group(1).split(',')]
            cl={r['mutation_id']:r['cluster_id'] for r in csv.DictReader(open(pre+'.precluster.tsv'),delimiter='\t')}
            tc={str(i) for i,r in enumerate(rates) if r>0.9}; ids=[m for m in X if cl.get(m) in tc]
            res[k].append(est([X[m][0] for m in ids],[X[m][1] for m in ids]))
            leak[k].append(sum(clone[m]!=root for m in ids)); miss[k].append(sum(clone[m]==root for m in X)-sum(clone[m]==root for m in ids))
    print(f'== c{n}: median rho-hat (IQR) | non-trunk SNVs pulled in (median) | true-trunk SNVs left out (median)')
    for k in res:
        v=np.array(res[k]); extra='' if k=='true' else f' | in {np.median(leak[k]):.0f} | out {np.median(miss[k]):.0f}'
        print(f'  stage1 {k:5s}: {np.median(v):.4f} ({np.quantile(v,.25):.4f}-{np.quantile(v,.75):.4f}) zeros {int((v==0).sum())}{extra}')
