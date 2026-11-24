import sys
sys.path.insert(0,sys.argv[1])
from xlsxgrep import load
d=load('mmc2.xlsx')['Cell line clones (WGS and RNA)']; cur=None
d3=load('mmc3.xlsx')['WGS Clones&Stoks Catalogs']; ids=d3[2] if 'A388' in d3[2].values() else d3[1]
tot={}
for k,v in ids.items():
    tot[v]=sum(int(float(r.get(k,0))) for r in d3[3:] if r.get('A') and '>' in r['A'])
sig=load('mmc3.xlsx')['WGS Clones&Stoks Signatures']
h=[r for r in sig[:4] if 'SBS5' in r.values()][0]; S={}
for r in sig:
    nm=r.get('A'); S[nm]={h[c]:r[c] for c in r if c in h and str(h[c]).startswith('SBS') and r[c] not in ('0',) and r is not h}
rows=[]
for r in d[2:]:
    if r.get('A'): cur=r['A']
    if cur in('HCC38','MDA-MB-436','AU565','MDA-MB-453','BT-474') and str(r.get('D','')).startswith(('daughter','granddaughter')):
        nm=r.get('E'); days=r.get('C'); n=tot.get(nm)
        try: rate=round(n/float(days),1)
        except: rate=None
        print(cur,r.get('D'),nm,'days',days,'SNV',n,'perday',rate,S.get(nm))
