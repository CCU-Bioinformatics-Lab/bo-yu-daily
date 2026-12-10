import csv, math, collections
O='/bip8_disk/boyu114/autoexp_20261208b_data/subcn'; D='/bip8_disk/boyu114/autoexp_20261209_data/subcn'
modes={'floor':math.floor,'ceil':math.ceil,'round':lambda v:int(round(v))}
for n in (3,5):
  st=collections.defaultdict(lambda:[0,0.0,0.0]); bins=collections.Counter(); tot=0
  for s in range(851,891):
    p=(O if s<871 else D)+f'/c{n}/sim{s}/diplosim.tsv'
    for r in csv.DictReader(open(p),delimiter='\t'):
      h='A' if r['ALLELE']=='A' else 'B'; hp='HP1' if h=='A' else 'HP2'
      a=int(float(r[hp+'_ALT'])); d=a+int(float(r[hp+'_REF']))
      if a==0 or d==0: continue
      tot+=1; cn=float(r['CN_'+h]); frac=cn!=int(cn)
      bins['int' if not frac else ('(0,1)' if cn<1 else '(1,2)' if cn<2 else '>2')]+=1
      for m,f in modes.items():
        if int(f(cn))==1:
          k=(m,'frac' if frac else 'int'); st[k][0]+=1; st[k][1]+=a/d; st[k][2]+=float(r['TRUE_CCF'])
  print('c',n,'own-HP alt>0 SNVs',tot,dict(bins))
  for k,(c,v,t) in sorted(st.items()): print('  ',k,'n',c,'mean hVAF %.3f mean trueCCF %.3f'%(v/c,t/c))
