# 重算嘗試 18 表格，附 Clopper-Pearson 95% CI、配對 McNemar（精確）
import csv, sys
from scipy.stats import beta, binomtest
V='autoexp/20261209/hp_vs_base'
def cp(k,n):
    return (beta.ppf(.025,k,n-k+1) if k>0 else 0.0, beta.ppf(.975,k+1,n-k) if k<n else 1.0)
sets={'clean':['hold3','hold5','cnHG'],'leak0.006':['leak0.006_c3','leak0.006_c5'],'leak0.012':['leak0.012_c3','leak0.012_c5']}
bins=[(0,0.05),(0.05,0.10),(0.10,0.15),(0.15,9)]
for name,fs in sets.items():
    rows=[dict(r,src=f) for f in fs for r in csv.DictReader(open(f'{V}/{f}.tsv'),delimiter='\t')]
    for lo,hi in bins:
        for hiccf in [True,False]:
            R=[r for r in rows if lo<=float(r['gap'])<hi and (float(r['ccf_hi'])>=0.85)==hiccf]
            n=len(R)
            if n==0: continue
            h=sum(int(r['hp_apart']) for r in R); b=sum(int(r['base_apart']) for r in R)
            hb=sum(int(r['hp_apart'])>int(r['base_apart']) for r in R); bh=sum(int(r['hp_apart'])<int(r['base_apart']) for r in R)
            p=binomtest(hb,hb+bh).pvalue if hb+bh else 1
            tr=sum(float(r['ccf_hi'])==1.0 for r in R)
            print(f"{name}\tgap {lo}-{hi}\t{'hi' if hiccf else 'lo'}\tn={n}\tHP {h/n:.2f} [{cp(h,n)[0]:.2f},{cp(h,n)[1]:.2f}]\tbase {b/n:.2f} [{cp(b,n)[0]:.2f},{cp(b,n)[1]:.2f}]\tHP-only {hb} base-only {bh} McNemar p={p:.3g}\tpairs_with_trunk={tr}")
    print()
rows=[dict(r,src=f) for f in sets['clean'] for r in csv.DictReader(open(f'{V}/{f}.tsv'),delimiter='\t')]
print('clean high-CCF gap<0.10 pairs:')
for r in rows:
    if float(r['gap'])<0.10 and float(r['ccf_hi'])>=0.85: print(' ',r['src'],r['seed'],r['ccf_hi'],r['ccf_lo'],r['gap'],r['n_lo'],r['hp_apart'],r['base_apart'])
