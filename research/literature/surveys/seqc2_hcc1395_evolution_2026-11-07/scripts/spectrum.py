"""HCC1395 SEQC2 v1.2.1 SNV spectrum, signature refit by CCF class, clustered-SNV counts. Read-only."""
import sys as _s; _s.path.extend(['/home/boyu114/.local/lib/python3.10/site-packages','/home/boyu114/.local/lib/python3.10/site-packages'])
import gzip,sys,random,json
import numpy as np
from scipy.optimize import nnls
sys.path.insert(0,sys.argv[1])
from xlsxgrep import load
VCF='/big8_disk/boyu114/benchmark_data/SEQC2/release_v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz'
BED='/big8_disk/boyu114/benchmark_data/SEQC2/release_v1.2.1/High-Confidence_Regions_v1.2.bed'
REF='/big8_disk/ref/GRCh38_no_alt_analysis_set.fasta'
CCF=sys.argv[2]; MMC1=sys.argv[3]
seqs={};name=None;buf=[]
want={f'chr{i}' for i in range(1,23)}|{'chrX','chrY'}
with open(REF) as fh:
    for l in fh:
        if l[0]=='>':
            if name in want: seqs[name]=''.join(buf).upper()
            name=l[1:].split()[0];buf=[]
        elif name in want: buf.append(l.strip())
    if name in want: seqs[name]=''.join(buf).upper()
comp=str.maketrans('ACGT','TGCA')
snv=[]
with gzip.open(VCF,'rt') as fh:
    for l in fh:
        if l[0]=='#':continue
        f=l.split('\t');c,p,r,a=f[0],int(f[1]),f[3],f[4]
        if len(r)!=1 or len(a)!=1: continue
        tv=[x[5:] for x in f[7].split(';') if x.startswith('TVAF=')]
        t=seqs[c][p-2:p+1]
        if 'N' in t: continue
        assert t[1]==r,(c,p,r,t)
        if r in 'AG':
            t=t.translate(comp)[::-1];a=a.translate(comp);r=r.translate(comp)
        snv.append((c,p,r+'>'+a,t,float(tv[0]) if tv and tv[0]!='.' else None,f[6]))
print('SNVs',len(snv),'filters',{k:sum(1 for s in snv if s[5]==k) for k in set(s[5] for s in snv)},'chroms',len({s[0] for s in snv}))
d=load(MMC1)['PCAWG Platinum signatures']; hdr=d[0]
cols={v:k for k,v in hdr.items()}
keys=[(r['A'],r['B']) for r in d[1:]]; idx={k:i for i,k in enumerate(keys)}
SET=['SBS1','SBS2','SBS3','SBS5','SBS8','SBS13','SBS17a','SBS17b','SBS18','SBS30']
M=np.array([[float(r[cols[s]]) for s in SET] for r in d[1:]])
def cat(ss):
    v=np.zeros(96)
    for s in ss: v[idx[(s[2],s[3])]]+=1
    return v
def six(ss):
    n=len(ss);o={}
    for m in ['C>A','C>G','C>T','T>A','T>C','T>G']: o[m]=round(sum(1 for s in ss if s[2]==m)/max(n,1),3)
    tcw=sum(1 for s in ss if s[2] in('C>T','C>G') and s[3][0]=='T' and s[3][2] in 'AT')/max(n,1)
    cpg=sum(1 for s in ss if s[2]=='C>T' and s[3][2]=='G')/max(n,1)
    o['TCW_C>T/G']=round(tcw,3);o['NCG_C>T']=round(cpg,3);return o
rng=np.random.default_rng(1)
def fit(ss,B=200):
    v=cat(ss);x,_=nnls(M,v);rec=M@x
    cos=float(v@rec/(np.linalg.norm(v)*np.linalg.norm(rec)))
    n=int(v.sum());bs=[]
    for _ in range(B):
        w=rng.multinomial(n,v/n);y,_=nnls(M,w.astype(float));bs.append(y/y.sum())
    bs=np.array(bs)
    return {'n':n,'cos':round(cos,3),'frac':{s:(round(float(x[i]/x.sum()),3),round(float(np.quantile(bs[:,i],.025)),3),round(float(np.quantile(bs[:,i],.975)),3)) for i,s in enumerate(SET) if np.quantile(bs[:,i],.975)>=0.02}}
print('ALL',six(snv));print('ALLfit',fit(snv))
pos={(s[0],s[1]):s for s in snv}
rows=[l.split('\t') for l in open(CCF).read().splitlines()]
print(rows[0])
h={k:i for i,k in enumerate(rows[0])}
groups={'CCF>=0.8':[], 'CCF0.55-0.8':[], 'CCF0.35-0.55':[], 'CCF0.15-0.35':[], 'CCF<0.15':[], 'VAF>=0.9 (LOH区早期)':[]}
for r in rows[1:]:
    k=(r[0],int(r[1]))
    if k not in pos: continue
    c=float(r[h['ccf']]) if 'ccf' in h else float(r[-1])
    g='CCF>=0.8' if c>=.8 else 'CCF0.55-0.8' if c>=.55 else 'CCF0.35-0.55' if c>=.35 else 'CCF0.15-0.35' if c>=.15 else 'CCF<0.15'
    groups[g].append(pos[k])
groups['VAF>=0.9 (LOH区早期)']=[s for s in snv if s[4] and s[4]>=.9]
groups['TVAF0.05-0.11']=[s for s in snv if s[4] and .05<=s[4]<.11]
groups['TVAF0.12-0.18']=[s for s in snv if s[4] and .12<=s[4]<.18]
for g,ss in groups.items():
    print(g,six(ss));print('   ',fit(ss))
# clustering
bychr={}
for s in snv: bychr.setdefault(s[0],[]).append(s)
near=[]; foci=[]
for c,ss in bychr.items():
    ss.sort(key=lambda s:s[1]);ps=[s[1] for s in ss]
    for i in range(len(ps)-1): near.append(ps[i+1]-ps[i])
    i=0
    while i+5<len(ps):
        j=i+5
        if (ps[j]-ps[i])/5<=1000:
            while j+1<len(ps) and (ps[j+1]-ps[i])/(j+1-i)<=1000: j+=1
            foci.append((c,ps[i],ps[j],j-i+1,ss[i:j+1])); i=j+1
        else: i+=1
near=np.array(near)
print('pairs IMD<1kb',(near<1000).sum(),(near<1000).mean(),'<100bp',(near<100).sum(),'<10bp',(near<10).sum(),'pairs',len(near))
n_foci=sum(f[3] for f in foci)
print('kataegis-like foci (>=6 SNV, mean IMD<=1kb):',len(foci),'SNVs',n_foci,round(n_foci/len(snv),4))
for f in sorted(foci,key=lambda f:-f[3])[:10]:
    tv=[s[4] for s in f[4] if s[4]]
    print('  ',f[0],f[1],f[2],'n',f[3],'TCW',round(sum(1 for s in f[4] if s[2] in('C>T','C>G') and s[3][0]=='T' and s[3][2] in 'AT')/f[3],2),'TVAF med',round(float(np.median(tv)),3))
allf=[s for f in foci for s in f[4]];print('foci six',six(allf))
# same-clone signal: TVAF difference for close pairs vs far pairs
def diff(lo,hi):
    d=[]
    for c,ss in bychr.items():
        for i in range(len(ss)-1):
            g=ss[i+1][1]-ss[i][1]
            if lo<=g<hi and ss[i][4] and ss[i+1][4]: d.append(abs(ss[i][4]-ss[i+1][4]))
    return len(d),round(float(np.median(d)),3)
print('median |TVAF diff| neighbours: <100',diff(0,100),'100-1k',diff(100,1000),'1k-10k',diff(1000,10000),'10k-100k',diff(10000,100000))
# uniform null over HC regions
reg={}
for l in open(BED):
    c,a,b=l.split()[:3];reg.setdefault(c,[]).append((int(a),int(b)))
totals={c:sum(b-a for a,b in r) for c,r in reg.items()}
print('HC Mb',round(sum(totals[c] for c in bychr if c in totals)/1e6,1),'density /Mb',round(len(snv)/sum(totals[c] for c in bychr if c in totals)*1e6,2))
res=[]
for rep in range(5):
    cnt=0;tot=0
    for c,ss in bychr.items():
        r=reg[c];w=np.array([b-a for a,b in r],float);n=len(ss)
        ch=rng.choice(len(r),n,p=w/w.sum())
        p=np.sort(np.array([r[i][0] for i in ch])+rng.integers(0,w[ch].astype(int)))
        dd=np.diff(p);cnt+=(dd<1000).sum();tot+=len(dd)
    res.append(cnt/tot)
print('null frac IMD<1kb in HC regions',[round(x,5) for x in res])
