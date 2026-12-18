"""M6c vs another kpath at 1%, only trees where both exist. usage: python3 diff.py <kpath file> <set...>"""
import glob,csv,collections,sys
D='/bip8_disk/boyu114/autoexp_20261218_data/sets/';F=sys.argv[1]
def K(f,al=.01):
  k=1
  for l in open(f):
    p=l.split('\t')
    if float(p[3])>al:break
    k=int(p[0])+1
  return k
tot=collections.Counter()
for s in sys.argv[2:]:
  c=collections.Counter()
  for f in sorted(glob.glob(D+s+'/s*/'+F)):
    W=f[:-len(F)]
    try: a,b=K(W+'kpath6c.tsv'),K(f);i=open(W+'ident_c.tsv').read().split('\t')
    except FileNotFoundError: continue
    t=(int(i[0]),int(i[1]));sep=i[0]==i[2];c['n']+=1;c['sep']+=sep
    for nm,k in(('old',a),('new',b)):
      c[nm+'_all']+=k in t;c[nm+'_over']+=k>t[1]
      if sep:c[nm+'_sep']+=k in t
    if a!=b:print(' ',s,W.split('/s')[-1].strip('/'),'truth',t,'sep' if sep else 'NOT',i[3],'old',a,'new',b)
  tot.update(c);print(s,dict(c))
print('TOTAL',dict(tot))
