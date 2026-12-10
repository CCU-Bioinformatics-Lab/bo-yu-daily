import sys, csv, collections
sys.path.insert(0, 'autoexp/20261208b')
import score_clusters as S
D='/bip8_disk/boyu114/autoexp_20261209_data'; B='autoexp/20261209'
out=open(f'{B}/verify_1/v1_cn.tsv','w'); out.write('set\tmode\tn\tseed\tk_true\tk_pre\tcompat\tko_floor\tko_ceil\tko_round\tko_mode\n')
for st,(a,b) in (('base',(851,870)),('hold',(871,890))):
  for m in ('floor','ceil','round'):
    for n in (3,5):
      CD=f'{B}/run_{st}_{m}_c{n}'
      import os
      if not os.path.isdir(CD): continue
      rows=[]
      for s in range(a,b+1):
        r=S.score(f'{D}/subcn_{m}/c{n}',CD,s)
        ko={mm:S.k_oracle(f'{D}/subcn_{mm}/c{n}',s) for mm in ('floor','ceil','round')}
        rows.append((r,ko))
        out.write(f"{st}\t{m}\t{n}\t{s}\t{r['k_true']}\t{r['k_pre']}\t{r['compat_ok']}\t{ko['floor']}\t{ko['ceil']}\t{ko['round']}\t{ko[m]}\n")
      c=sum(r['compat_ok'] for r,_ in rows)
      ok_low=sum(1 for r,ko in rows if r['compat_ok'] and ko[m]<n)
      fail_low=sum(1 for r,ko in rows if not r['compat_ok'] and ko[m]<n)
      ok_lowF=sum(1 for r,ko in rows if r['compat_ok'] and ko['floor']<n)
      fail_lowC=sum(1 for r,ko in rows if not r['compat_ok'] and ko['ceil']<n)
      print(st,m,n,'compat',c,'| compat&ko(own)<n',ok_low,'fail&ko(own)<n',fail_low,'| ko<n counts floor/ceil/round',[sum(ko[x]<n for _,ko in rows) for x in ('floor','ceil','round')], 'under',sum(r['k_pre']<n for r,_ in rows),'over',sum(r['k_pre']>n for r,_ in rows))
