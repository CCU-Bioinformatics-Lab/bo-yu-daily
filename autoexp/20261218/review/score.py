"""usage: python3 score.py <set...>  right/under/over at 1% (and 5%) per true K, all trees, no oracle filter"""
import glob,csv,collections,sys
D='/bip8_disk/boyu114/autoexp_20261218_data/sets/'
BAD=('x','0','artifact','artefact','ART','NA','')
def K(f,al):
  k=1
  for l in open(f):
    p=l.split('\t')
    if float(p[3])>al:break
    k=int(p[0])+1
  return k
for S in sys.argv[1:]:
  o=collections.defaultdict(list);tot=0
  for W in glob.glob(D+S+'/s*'):
    tot+=1
    try:
      open(W+'/work/pruned.ok').close()
      tc={r['mutation_id']:r['clone'] for r in csv.DictReader(open(W+'/in/truth.tsv'),delimiter='\t')}
      n=collections.Counter(tc[r['mutation_id']] for r in csv.DictReader(open(W+'/work/a1.tsv'),delimiter='\t') if tc.get(r['mutation_id'],'x') not in BAD)
      t=(sum(v>=5 for v in n.values()),len(n));o[t[0]].append((W.split('/s')[-1],t,K(W+'/kpath6c.tsv',.01),K(W+'/kpath6c.tsv',.05)))
    except FileNotFoundError: pass
  for k in sorted(o):
    v=o[k];f=lambda i:f"right {sum(x[i] in x[1] for x in v)}/{len(v)} under {sum(x[i]<x[1][0] for x in v)} over {sum(x[i]>x[1][1] for x in v)}"
    print(f'{S:12s} K={k} | 1%: {f(2)} | 5%: {f(3)} | answers',dict(collections.Counter(x[2] for x in v)), f'(dirs {tot})')
