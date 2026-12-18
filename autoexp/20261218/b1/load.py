import csv,numpy as np
B='/bip8_disk/boyu114/autoexp_20261218_data/sets/'
def load(st,s):
    d=f'{B}{st}/s{s}/in/'
    ids=[];a=[];n=[];h=[];oth=[]
    for r in csv.DictReader(open(d+'data_hp.tsv'),delimiter='\t'):
        k='1' if r['snv_hp']=='HP1' else '2'
        if r['snv_hp'] not in('HP1','HP2'): continue
        o='2' if k=='1' else '1'
        ids.append(r['mutation_id']);a.append(int(r['alt_hp'+k]));n.append(int(r['ref_hp'+k])+a[-1]);h.append(int(k))
        oth.append((int(r['alt_hp'+o]),int(r['ref_hp'+o]),int(r['alt_unphased']),int(r['ref_unphased'])))
    ix={m:i for i,m in enumerate(ids)};P=[]
    for r in csv.DictReader(open(d+'pairs.tsv'),delimiter='\t'):
        if r['mutation_i'] in ix and r['mutation_j'] in ix:
            P.append((ix[r['mutation_i']],ix[r['mutation_j']])+tuple(int(r[c]) for c in('n11','n10','n01','n00')))
    return ids,np.array(a),np.array(n),np.array(h),np.array(oth),np.array(P,int).reshape(-1,6)
def truth(st,s,ids):
    d=f'{B}{st}/s{s}/in/'
    t={r['mutation_id']:(r['clone'],float(r['true_ccf'])) for r in csv.DictReader(open(d+'truth.tsv'),delimiter='\t')}
    tr=[(r['clone'],r['parent'],float(r['true_ccf'])) for r in csv.DictReader(open(d+'truth_tree.tsv'),delimiter='\t')]
    return [t[i] for i in ids],tr
def ktrue(a,t):
    from collections import Counter
    c=Counter(x[0] for x,y in zip(t,a) if y>0)
    return sum(v>=5 for v in c.values()),len(c),c
