"""Test level of M6c: right / under / over on separable (ident_c) and all trees. usage: python3 level.py <set...>"""
import glob,csv,collections,sys
D='/bip8_disk/boyu114/autoexp_20261218_data/sets/';R=[]
for S in sys.argv[1:]:
  for W in glob.glob(D+S+'/s*'):
    try:
      tc={r['mutation_id']:r['clone'] for r in csv.DictReader(open(W+'/in/truth.tsv'),delimiter='\t')}
      n=collections.Counter(tc[r['mutation_id']] for r in csv.DictReader(open(W+'/work/a1.tsv'),delimiter='\t') if r['mutation_id'] in tc)
      i=open(W+'/ident_c.tsv').read().split('\t');P=[l.split('\t') for l in open(W+'/'+__import__("os").environ.get("KP","kpath6c.tsv")+'')]
      R.append((S+W[len(D+S):],sum(v>=5 for v in n.values()),len(n),i[0]==i[2],P))
    except FileNotFoundError: pass
def K(P,a):
  k=1
  for p in P:
    if float(p[3])>a:break
    k=int(p[0])+1
  return k
print('trees',len(R),'separable',sum(r[3] for r in R));print('level\tseparable right\tunder\tover\tall right')
for a in(.1,.05,.03,.02,.01,.005,.002,.001,1e-4):
  s=[r for r in R if r[3]];print(a,sum(K(r[4],a) in r[1:3] for r in s),sum(K(r[4],a)<r[1] for r in s),sum(K(r[4],a)>r[2] for r in s),sum(K(r[4],a) in r[1:3] for r in R),sep='\t')
for r in R:
  if r[3] and K(r[4],.05)>r[2]:
    q=[p for p in r[4] if int(p[0])>=r[2]][0];print(r[0],'K',r[2],'false split T',q[1],'p_emp',q[2],'p_gamma',q[3],q[7][:90].strip())
