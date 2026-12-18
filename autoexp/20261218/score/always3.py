import glob,csv,collections,sys
D='/bip8_disk/boyu114/autoexp_20261218_data/sets/'
for S in sys.argv[1:]:
  n5=anyk=N=0;alt=[]
  for W in glob.glob(D+S+'/s*'):
    try: tc={r['mutation_id']:r['clone'] for r in csv.DictReader(open(W+'/in/truth.tsv'),delimiter='\t')};n=collections.Counter(tc[r['mutation_id']] for r in csv.DictReader(open(W+'/work/a1.tsv'),delimiter='\t') if r['mutation_id'] in tc)
    except FileNotFoundError: continue
    k=sum(v>=5 for v in n.values());N+=1;n5+=k==3;anyk+=3 in(k,len(n));k!=3 and alt.append((W.split('/s')[-1],k,len(n)))
  print(S,'trees',N,'K>=5 rule is 3:',n5,'| 3 counts as right:',anyk,alt if len(alt)<9 else len(alt))
