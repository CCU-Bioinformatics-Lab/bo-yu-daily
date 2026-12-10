"""hg008like sims: 1+1 trunk rho-hat (true trunk, depth>=15) before/after dropping top 1%/2% |z|; compare real HG008 0.0182 -> 0.0104/0.0061."""
import csv, numpy as np
D='/bip8_disk/boyu114/autoexp_20261209_data/hg008like'
def est(a,d):
    p=min(a.sum()/d.sum(),0.9995); return max(((a-d*p)**2/(d*p*(1-p))).mean()-1,0)/(d.mean()-1),p
A={0:[],1:[],2:[]}
for n in (3,5):
  for s in range(951,971):
    I=f'{D}/c{n}/in{s}'
    tt=list(csv.DictReader(open(f'{I}/truth_tree.tsv'),delimiter='\t')); root=[r['clone'] for r in tt if r['parent']=='root'][0]
    clone={r['mutation_id']:r['clone'] for r in csv.DictReader(open(f'{I}/truth.tsv'),delimiter='\t')}
    a=[];d=[]
    for r in csv.DictReader(open(f'{I}/data_hp.tsv'),delimiter='\t'):
        if r['snv_hp'] not in ('HP1','HP2') or clone[r['mutation_id']]!=root: continue
        h=r['snv_hp'][-1]; x=int(r['alt_hp'+h]); m=x+int(r['ref_hp'+h])
        if m>=15: a.append(x); d.append(m)
    a=np.array(a,float); d=np.array(d,float); r0,p=est(a,d); z=(a-d*p)/np.sqrt(d*p*(1-p)); o=np.argsort(-z**2)
    A[0].append(r0)
    for f in (1,2): k=o[int(f/100*len(a)):]; A[f].append(est(a[k],d[k])[0])
for f in (0,1,2): print(f'drop {f}%: median {np.median(A[f]):.4f}  ratio to full {np.median(np.array(A[f])/np.maximum(A[0],1e-9)):.2f}')
