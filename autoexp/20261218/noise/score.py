"""K on the noisy sets. strict = K_true (clones with >= 5 SNVs at alt >= 1) or K_any; also split by whether the noiseless twin tree is separable (ident2).
usage: python3 score.py <arm...>"""
import glob,csv,collections,sys
D='/bip8_disk/boyu114/autoexp_20261218_data/sets/'
for S,tw in(('nfix','fix'),('ntune','tune')):
  R={}
  for W in glob.glob(D+S+'/s*'):
    try:
      tc={r['mutation_id']:r['clone'] for r in csv.DictReader(open(W+'/in/truth.tsv'),delimiter='\t')}
      n=collections.Counter(tc[r['mutation_id']] for r in csv.DictReader(open(W+'/work/a1.tsv'),delimiter='\t') if r['mutation_id'] in tc); s=W.split('/s')[-1]
      try: i=open(f'{D}{tw}/s{s}/ident2.tsv').read().split('\t'); sep=i[0]==i[2]
      except FileNotFoundError: sep=None
      R[s]=(sum(v>=5 for v in n.values()),len(n),sep,{a:int(open(f'{W}/k_{a}.txt').read()) for a in sys.argv[1:] if glob.glob(f'{W}/k_{a}.txt')})
    except FileNotFoundError: pass
  for a in sys.argv[1:]:
    v={s:(t,x,p,k[a]) for s,(t,x,p,k) in R.items() if a in k}; ok=lambda q:q[3] in q[:2]
    if v: print(f"{S:5s} {a:5s} n {len(v)} strict {sum(map(ok,v.values()))} under {sum(q[3]<q[0] for q in v.values())} over {sum(q[3]>q[1] for q in v.values())} | separable (noiseless) {sum(ok(q) for q in v.values() if q[2])}/{sum(q[2] is True for q in v.values())} | by K "+' '.join(f"{t}:{sum(ok(q) for q in v.values() if q[0]==t)}/{sum(q[0]==t for q in v.values())}" for t in sorted({q[0] for q in v.values()})))
  if 'm2b' in sys.argv: print('   separable, m2b wrong:',sorted((int(s),t,k['m2b']) for s,(t,x,p,k) in R.items() if p and 'm2b' in k and k['m2b'] not in (t,x)))
