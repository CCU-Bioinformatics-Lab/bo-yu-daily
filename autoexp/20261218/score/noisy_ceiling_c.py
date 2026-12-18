"""Which noisy trees are separable (ident_n: every pair of clones >= .95 power) and how the arms do on them. Also expected score of the ceiling (product-free: min pair power).
usage: python3 noisy_ceiling.py <set> <arm...>"""
import glob,csv,collections,sys
D='/bip8_disk/boyu114/autoexp_20261218_data/sets/';S=sys.argv[1];R={}
for W in glob.glob(D+S+'/s*'):
  try:
    tc={r['mutation_id']:r['clone'] for r in csv.DictReader(open(W+'/in/truth.tsv'),delimiter='\t')}
    n=collections.Counter(tc[r['mutation_id']] for r in csv.DictReader(open(W+'/work/a1.tsv'),delimiter='\t') if r['mutation_id'] in tc)
    i=open(W+'/ident_c.tsv').read().rstrip('\n').split('\t')
    k={a:int(open(f'{W}/k_{a}.txt').read()) for a in sys.argv[2:] if glob.glob(f'{W}/k_{a}.txt')}
    R[int(W.split('/s')[-1])]=(sum(v>=5 for v in n.values()),len(n),i[0]==i[2],float(i[3]),i[4] if len(i)>4 else '',k)
  except FileNotFoundError: pass
print(S,'trees',len(R),'separable with noise',sum(r[2] for r in R.values()))
for a in sys.argv[2:]:
  q={s:r for s,r in R.items() if a in r[5]};ok=lambda r:r[5][a] in r[:2]
  for lab,f in(('separable',lambda r:r[2]),('not',lambda r:not r[2])):
    x=[r for r in q.values() if f(r)];print(f"  {a:6s} {lab:9s} right {sum(map(ok,x))}/{len(x)} under {sum(r[5][a]<r[0] for r in x)} over {sum(r[5][a]>r[1] for r in x)}")
a=sys.argv[-1];print('  wrong,',a);[print('   ',s,'K',r[0],r[1],'got',r[5][a],'sep' if r[2] else 'NOT','pow',r[3],r[4]) for s,r in sorted(R.items()) if a in r[5] and r[5][a] not in r[:2]]
