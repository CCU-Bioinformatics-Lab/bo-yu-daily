import csv,collections
D='/bip8_disk/boyu114/autoexp_20261221_data'; t=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
tot=collections.Counter(); per={}
def load(A,S,s,r): return {x['mutation_id']:x['clone_id'] for x in t(f'{D}/runs/{A}/{S}/s{s}/r{r}/map.tsv')}
for S in('D1','D2','D3'):
  for T in t(f'sets/{S}.tsv'):
    s=T['seed'];A_,B_=T['pair'].split('/')
    par={x['clone']:x['parent'] for x in t(f'{D}/sets_cl/{S}/s{s}/r0/in/truth_tree.tsv')}
    def anc(a,b):
        while b in par:
            b=par[b]
            if a==b:return True
        return False
    rel='line' if anc(A_,B_) or anc(B_,A_) else 'sib'
    for r in range(3):
        I=f'{D}/sets_cl/{S}/s{s}/r{r}'
        tr={x['mutation_id']:x['clone'] for x in t(I+'/in/truth.tsv')}
        cn={'m'+x['VAR_POS']:(float(x['CN_A']),float(x['CN_B'])) for x in t(I+'/work/sim/diplosim.tsv')}
        hp={x['mutation_id']:x['snv_hp'] for x in t(I+'/in/data_hp.tsv')}
        L={a:load(a,S,s,r) for a in('jcn_m1b_na_cl','jcn_mean2_cl','jcn_rule_cl')}
        k=collections.Counter()
        for p in t(I+'/in/pairs.tsv'):
            i,j=p['mutation_i'],p['mutation_j'];h=0 if p['hap']=='HP1' else 1
            if not(int(p['n10'])>=2 and int(p['n01'])>=2 and int(p['n11'])==0):continue
            if hp[i]!=p['hap'] or hp[j]!=p['hap']:continue
            one=cn[i][h]==1 and cn[j][h]==1
            a,b=tr[i],tr[j]
            c='art' if '0' in(a,b) else 'same' if a==b else 'line' if anc(a,b) or anc(b,a) else 'sib'
            cp={a,b}=={A_,B_}
            for nm,on in(('all',1),('1copy',one)):
                if not on:continue
                k[nm,c]+=1
                if cp:k[nm,'closepair']+=1
                for q,l in L.items():
                    if i in l and j in l and l[i]==l[j]:
                        k[nm,q,c]+=1
                        if cp:k[nm,q,'closepair']+=1
        tot+=k;tot['rel',rel]+=1
        for nm in('all','1copy'):
            if k[nm,'closepair']:tot['draws with proof',nm,rel]+=1
            for q in L:
                if k[nm,q,'closepair']:tot['draws proof inside ONE answer cluster',nm,q,rel]+=1
        if k['all','closepair']:print(s,r,rel,'proof pairs all/1copy',k['all','closepair'],k['1copy','closepair'],'| in one answer cluster (1copy) A7,A8b,A12b',*[k['1copy',q,'closepair'] for q in L])
for x,y in sorted(tot.items(),key=str):print(x,y)
