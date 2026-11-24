import sys,re
sys.path.insert(0,sys.argv[1])
from xlsxgrep import load
d3=load('mmc3.xlsx'); d2=load('mmc2.xlsx')
print(list(d3)); print(list(d2))
s=d3['COSMIC CellLines Signatures']; hdr=s[1]
for r in s[2:]:
    if r.get('A') in ('HCC1395','HCC38','MDA-MB-436','HCC1937','HCC1954','BT-474','MDA-MB-453','AU565'):
        print(r['A'],'acc',round(float(r['C']),3),{hdr[c]:r[c] for c in r if c not in 'ABC' and r[c] not in('0',)})
# WES catalog total of HCC1395
c=d3['COSMIC CellLines Catalogs']; h=c[1]; col=[k for k,v in h.items() if v=='HCC1395'][0]
tot=sum(int(float(r.get(col,0))) for r in c[2:]); print('HCC1395 catalogue total',tot)
bytype={}
for r in c[2:]:
    bytype[r['A']]=bytype.get(r['A'],0)+int(float(r.get(col,0)))
print(bytype)
sub={}
for r in c[2:]:
    sub[(r['A'],r['B'])]=int(float(r.get(col,0)))
print('TCW C>T/C>G', sum(v for (m,t),v in sub.items() if m in('C>T','C>G') and t[0]=='T' and t[2] in 'AT'))
# clones
t=d2['Cell line clones (WGS and RNA)']; print(t[1])
lines=('HCC38','MDA-MB-436','MDA-MB-453','BT-474','AU565')
keep={}
for r in t[2:]:
    if r.get('A') in lines:
        print([r.get(k) for k in sorted(r)][:12]); keep[r.get('E')]=r
for nm in d3:
    if 'WGS' in nm: print(nm,len(d3[nm]))
sig=[n for n in d3 if 'WGS' in n and 'Sig' in n]
print(sig)
for nm in sig:
    s=d3[nm]; h=None
    for r in s[:4]:
        if 'SBS1' in r.values() or 'SBS5' in r.values(): h=r
    for r in s:
        if any(str(v).startswith(lines) for v in list(r.values())[:2]):
            print(nm,{h.get(c,c):r[c] for c in r if r[c] not in ('0',)})
cat=[n for n in d3 if 'WGS' in n and 'Catalog' in n][0]
c=d3[cat]; ids=c[2] if 'A388' in c[2].values() else c[1]; 
kind=c[1]
for k,v in ids.items():
    if str(v).startswith(lines):
        tot=sum(int(float(r.get(k,0))) for r in c[3:] if r.get('A') and '>' in r['A'])
        print('CAT',v,kind.get(k),tot)
