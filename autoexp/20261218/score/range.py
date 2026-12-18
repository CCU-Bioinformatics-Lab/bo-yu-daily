"""Clone-count RANGE from the B1 posterior: add K by posterior until >= 90%. coverage of the truth, size, accuracy when one value is left. usage: python3 range.py <set...>"""
import glob,csv,collections,sys
D='/bip8_disk/boyu114/autoexp_20261218_data/sets/'
for S in sys.argv[1:]:
  c=N=z=o=ok=0;miss=[]
  for W in glob.glob(D+S+'/s*'):
    try:
      tc={r['mutation_id']:r['clone'] for r in csv.DictReader(open(W+'/in/truth.tsv'),delimiter='\t')}
      n=collections.Counter(tc[r['mutation_id']] for r in csv.DictReader(open(W+'/work/a1.tsv'),delimiter='\t') if r['mutation_id'] in tc)
      p=[float(x) for x in open(W+'/b1_post.tsv').read().split()]
    except FileNotFoundError: continue
    k={sum(v>=5 for v in n.values()),len(n)};s=[];t=0
    for j in sorted(range(5),key=lambda j:-p[j]):
      s.append(j+1);t+=p[j]
      if t>=.9:break
    h=bool(k&set(s));N+=1;c+=h;z+=len(s);o+=len(s)==1;ok+=h and len(s)==1
    if not h:miss.append((W.split('/s')[-1],sorted(k),s))
  print(S,'cover',c,'/',N,'mean size %.2f'%(z/N),'single value right',ok,'/',o,'missed',miss)
