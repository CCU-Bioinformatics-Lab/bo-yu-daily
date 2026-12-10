import sys, re, filecmp
sys.path.insert(0,'autoexp/20261208b'); import score_clusters as S
B='autoexp/20261209'; D='/bip8_disk/boyu114/autoexp_20261209_data/hg008like'
for g,r in (('gate0.011','r0.011'),('gate0.017','r0.017')):
  for n in (3,5):
    on=[];same=0;offsame=0
    for s in range(951,971):
        t=open(f'{B}/run_try20_{g}_c{n}/r_s{s}.log').read()
        o='rho 0.0000' not in t; on.append(o)
        a=open(f'{B}/run_try20_{g}_c{n}/clusters_s{s}.tsv').read()
        if o: same+= a==open(f'{B}/run_try20_{r}_c{n}/clusters_s{s}.tsv').read()
        else: offsame+= a==open(f'{B}/run_try20_binomial_c{n}/clusters_s{s}.tsv').read()
    print(g,n,'on',sum(on),'identical to fixed when on',same,'identical to binomial when off',offsame)
for n in (3,5):
  for m in ('auto','gate0.017','r0.017','trunkrho'):
    rows=[S.score(f'{D}/c{n}',f'{B}/run_try20_{m}_c{n}',s) for s in range(951,971)]
    print(n,m,'k_pre-k_det',[r['k_pre']-r['k_detect'] for r in rows],'comp',sum(r['compat_ok'] for r in rows),'kdet<ktrue',sum(r['k_detect']<r['k_true'] for r in rows))
