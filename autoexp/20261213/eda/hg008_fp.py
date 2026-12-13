"""EDA: HG008 ONT PASS SNVs (ClairS-TO tumor-only v0.3.0; ClairS 0.5.1 T/N) vs NIST somatic smvar v0.4 inside its bed (chr1-22)."""
import gzip,bisect,statistics as s,re
N='/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_'
iv={}
for l in open(N+'all.bed'):
    f=l.split('\t'); iv.setdefault(f[0],[]).append((int(f[1]),int(f[2])))
for c in iv: iv[c].sort()
st={c:[a for a,_ in v] for c,v in iv.items()}
def inb(c,p):
    if c not in iv: return False
    i=bisect.bisect_right(st[c],p-1)-1
    return i>=0 and p-1<iv[c][i][1]
truth=set()
for l in gzip.open(N+'somatic_tumornormal.vcf.gz','rt'):
    if l[0]=='#': continue
    f=l.split('\t',8)
    if len(f[3])==1 and len(f[4])==1: truth.add((f[0],int(f[1]),f[4]))
ok=lambda c: re.fullmatch(r'chr([1-9]|1\d|2[0-2])',c)
nt=sum(1 for c,p,a in truth if ok(c) and inb(c,p))
for name,V in [('ClairS-TO',' /big8_disk/yungjen114/data/HG008/ONT/ClairS_TO_ss_v0_3_0/snv.vcf.gz'.strip()),('ClairS T/N','/bip8_disk/boyu114/hg008_clairs_ont/out/output.vcf.gz')]:
    tp=fp=out=0; fpaf=[]; tpaf=[]; mh=0
    for l in gzip.open(V,'rt'):
        if l[0]=='#': continue
        f=l.rstrip('\n').split('\t')
        if 'MultiHap' in f[6] and ok(f[0]) and inb(f[0],int(f[1])) : mh+=1
        if f[6]!='PASS' or len(f[3])!=1 or len(f[4])!=1 or not ok(f[0]): continue
        c,p=f[0],int(f[1])
        if not inb(c,p): out+=1; continue
        fmt=dict(zip(f[8].split(':'),f[9].split(':'))); af=float(fmt.get('AF','nan'))
        if (c,p,f[4]) in truth: tp+=1; tpaf.append(af)
        else: fp+=1; fpaf.append(af)
    lo=sum(a<0.2 for a in fpaf)
    print(f'{name}: in-bed truth {nt}, TP {tp} (recall {tp/nt:.2f}), FP {fp} (FP/TP {fp/max(tp,1):.3f}), outside-bed PASS {out}, medAF TP {s.median(tpaf):.2f} FP {s.median(fpaf):.2f}, FP AF<0.2 {lo} ({lo/max(tp,1):.3f} of TP), in-bed MultiHap-filtered {mh}')
