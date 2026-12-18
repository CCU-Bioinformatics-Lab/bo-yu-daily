"""Frozen rule of PROTOCOL 21:00 on one noisy set. usage: python3 judge.py <set> <new> <base...>"""
import glob,csv,collections,sys
from scipy.stats import binomtest
D='/bip8_disk/boyu114/autoexp_20261218_data/sets/';S,*arms=sys.argv[1:];R={}
for W in sorted(glob.glob(D+S+'/s*')):
  try:
    tc={r['mutation_id']:r['clone'] for r in csv.DictReader(open(W+'/in/truth.tsv'),delimiter='\t')}
    n=collections.Counter(tc[r['mutation_id']] for r in csv.DictReader(open(W+'/work/a1.tsv'),delimiter='\t') if r['mutation_id'] in tc)
    R[W.split('/s')[-1]]=(sum(v>=5 for v in n.values()),len(n),{a:int(open(f'{W}/k_{a}.txt').read() or 0) for a in arms})
  except FileNotFoundError as e: print('missing',e.filename)
ok=lambda r,a:r[2][a] in r[:2]
for a in arms:print(f"{S} {a:6s} n {len(R)} right {sum(ok(r,a) for r in R.values())} under {sum(r[2][a]<r[0] for r in R.values())} over {sum(r[2][a]>r[1] for r in R.values())} | by K "+' '.join(f'{t}:{sum(ok(r,a) for r in R.values() if r[0]==t)}/{sum(r[0]==t for r in R.values())}' for t in sorted({r[0] for r in R.values()})))
for b in arms[1:]:
  x=sum(ok(r,arms[0])and not ok(r,b) for r in R.values());y=sum(ok(r,b)and not ok(r,arms[0]) for r in R.values());print(f'{arms[0]} vs {b}: {x}:{y} p {binomtest(x,x+y).pvalue if x+y else 1:.3g}')
