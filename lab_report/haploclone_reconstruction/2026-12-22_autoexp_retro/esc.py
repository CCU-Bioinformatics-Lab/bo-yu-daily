import csv,collections
D='/bip8_disk/boyu114/autoexp_20261221_data'; t=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
tot=collections.Counter(); per={}
def load(A,S,s,r): return {x['mutation_id']:x['clone_id'] for x in t(f'{D}/runs/{A}/{S}/s{s}/r{r}/map.tsv')}
n=collections.Counter()
for S,s,A_,B_ in [(S,T['seed'],*T['pair'].split('/')) for S in('D1','D2','D3') for T in t(f'sets/{S}.tsv')]:
  for r in range(3):
    I=f'{D}/sets_cl/{S}/s{s}/r{r}'
    tr={x['mutation_id']:x['clone'] for x in t(I+'/in/truth.tsv')}
    cn={'m'+x['VAR_POS']:(float(x['CN_A']),float(x['CN_B'])) for x in t(I+'/work/sim/diplosim.tsv')}
    hp={x['mutation_id']:x['snv_hp'] for x in t(I+'/in/data_hp.tsv')}
    pr=[]
    for p in t(I+'/in/pairs.tsv'):
        i,j=p['mutation_i'],p['mutation_j'];h=0 if p['hap']=='HP1' else 1
        if int(p['n10'])>=2 and int(p['n01'])>=2 and int(p['n11'])==0 and hp[i]==hp[j]==p['hap'] and cn[i][h]==1==cn[j][h] and {tr[i],tr[j]}=={A_,B_}: pr.append((i,j) if tr[i]==A_ else (j,i))
    if not pr: continue
    l=load('jcn_m1b_na_cl',S,s,r); comp=collections.defaultdict(collections.Counter)
    for m,c in l.items(): comp[c][tr[m]]+=1
    da,db=[collections.Counter(l[m] for m in l if tr[m]==c).most_common(1)[0][0] for c in(A_,B_)]
    n['draws']+=1;n['true clones share main cluster']+=da==db
    print(s,f'r{r}','clones',A_,B_,'main cluster',da,db)
    for i,j in pr:
        if i in l and j in l: print('   proof SNVs in clusters',l[i],l[j],'| purity of the off-main one:',{c:dict(comp[c].most_common(4)) for c in {l[i],l[j]}-{da if da==db else None}})
print(n)
