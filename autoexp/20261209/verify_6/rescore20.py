"""Rescore try20/20b cluster files; paired comparisons; gate counts; trunk rho."""
import sys, re, glob, os, math
sys.path.insert(0, 'autoexp/20261208b')
import score_clusters as S
B='autoexp/20261209'; D='/bip8_disk/boyu114/autoexp_20261209_data/hg008like'
M=['auto','binomial','r0.011','r0.017','gate0.011','gate0.017','trunkrho']
R={}
for m in M:
    for n in (3,5):
        O=f'{B}/run_try20_{m}_c{n}'
        R[m,n]={s:S.score(f'{D}/c{n}',O,s) for s in range(951,971)}
print('method c3det/comp c5det/comp det_total')
for m in M:
    a=[sum(r[k] for r in R[m,n].values()) for n in (3,5) for k in ('detect_ok','compat_ok')]
    ov=sum(r['k_pre']>r['k_detect'] for r in R[m,3].values())
    print(m, f'{a[0]}/{a[1]}', f'{a[2]}/{a[3]}', a[0]+a[2], 'over3c',ov)
def sign(x,y):
    b=c=0
    for n in (3,5):
        for s in range(951,971):
            u,v=R[x,n][s]['detect_ok'],R[y,n][s]['detect_ok']
            b+=u>v; c+=v>u
    k=b+c; p=sum(math.comb(k,i) for i in range(0,min(b,c)+1))/2**k*2 if k else 1
    return b,c,min(p,1)
for x,y in [('gate0.017','auto'),('gate0.011','auto'),('gate0.017','gate0.011'),('r0.017','gate0.017'),('trunkrho','auto'),('gate0.017','trunkrho')]:
    for key in ('detect_ok','compat_ok'):
        b=c=0
        for n in (3,5):
            for s in range(951,971):
                u,v=R[x,n][s][key],R[y,n][s][key]; b+=u>v; c+=v>u
        k=b+c; p=min(1,2*sum(math.comb(k,i) for i in range(min(b,c)+1))/2**k) if k else 1
        print(f'{x} vs {y} {key}: {x} wins {b}, loses {c}, exact McNemar p={p:.4g}')
# gate counts
for m in ('gate0.011','gate0.017'):
    for n in (3,5):
        O=f'{B}/run_try20_{m}_c{n}'
        on=0; tot=0
        for s in range(951,971):
            t=open(f'{O}/r_s{s}.log').read(); tot+=1
            on+=bool(re.search(r'gate',t,re.I) and re.search(r'(open|on|split|fixed rho)',t,re.I))
        print(m,n,'logs mention gate:',on,'/',tot)
# trunkrho rho-hat
import statistics
for n in (3,5):
    v=[float(open(f'{B}/run_try20_trunkrho_c{n}/r_s{s}.rho').read().split()[-1]) for s in range(951,971)]
    print('trunkrho c',n,'median',statistics.median(v),'zeros',sum(x==0 for x in v),'min/max',min(v),max(v), 'in[0.0085,0.034]',sum(0.0085<=x<=0.034 for x in v))
