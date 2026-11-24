"""Neighbour-SNV HP concordance in HCC1395 from the existing real_per_snv table (t50, ref1/alt1/ref2/alt2 HP counts)."""
import sys,gzip,collections
T='/bip8_disk/boyu114/main_work/lab_report/2026-10-31_hcc1395_ppc_tuning/2026-10-31_diplosim_ppc_hcc1395_mult_t0.8/tables/real_per_snv.tsv'
CCF=sys.argv[1]
cn={}
for i,l in enumerate(open(CCF)):
    if i==0: continue
    f=l.split('\t'); cn[(f[0],int(f[1]))]=(int(f[2]),int(f[3]),float(f[7]))
rows=[l.rstrip('\n').split('\t') for l in open(T)]
h=rows[0]; print(h, len(rows)-1)
ix={k:i for i,k in enumerate(h)}
snv={}
for r in rows[1:]:
    a1,a2=int(r[ix['alt1']]),int(r[ix['alt2']])
    if a1+a2<3: continue
    fr=a1/(a1+a2)
    if fr>=.9: hp=1
    elif fr<=.1: hp=2
    else: continue
    snv[(r[0],int(r[1]))]=hp
print('assigned',len(snv),collections.Counter(snv.values()))
def balanced(k):
    if k not in cn: return False
    t,m,_=cn[k]; return m>0 and t-m==m
byc=collections.defaultdict(list)
for k in snv: byc[k[0]].append(k[1])
BINS=[(0,100),(100,1000),(1000,5000),(5000,20000),(20000,100000)]
for name,flt in (('all CN',lambda k:True),('balanced CN (major=minor>0)',balanced),('minor>0',lambda k:k in cn and cn[k][1]>0)):
    res={b:[0,0] for b in BINS}
    for c,ps in byc.items():
        ps=sorted(ps)
        for a,b in zip(ps,ps[1:]):
            g=b-a
            if not(flt((c,a)) and flt((c,b))): continue
            for bn in BINS:
                if bn[0]<=g<bn[1]:
                    res[bn][1]+=1; res[bn][0]+= snv[(c,a)]==snv[(c,b)]
    print(name,{f'{b[0]}-{b[1]}':(v[0],v[1],round(v[0]/v[1],3) if v[1] else None) for b,v in res.items()})
foci=[('chr17',79974089,80033852),('chr14',106260409,106300830),('chr22',22816187,22837081),('chr2',68584301,68589860),('chr2',44942972,44950964),('chr2',45005499,45014143),('chr3',78940888,78942562),('chr3',71327944,71329696),('chr15',46250127,46254685),('chr4',190108307,190112507)]
V='/big8_disk/boyu114/benchmark_data/SEQC2/release_v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz'
refs=collections.defaultdict(list)
with gzip.open(V,'rt') as fh:
    for l in fh:
        if l[0]=='#':continue
        f=l.split('\t');refs[f[0]].append((int(f[1]),f[3],f[4]))
for c,a,b in foci:
    hs=[snv.get((c,p)) for p,_,_ in refs[c] if a<=p<=b]
    rb=collections.Counter(r for p,r,_ in refs[c] if a<=p<=b)
    cc=[cn[(c,p)] for p,_,_ in refs[c] if a<=p<=b and (c,p) in cn]
    print(c,a,b,'n',len(hs),'HP1',hs.count(1),'HP2',hs.count(2),'none',hs.count(None),'ref bases',dict(rb),'CN',collections.Counter((x[0],x[1]) for x in cc).most_common(2))
