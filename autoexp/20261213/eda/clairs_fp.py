"""EDA: ClairS v0.4.0-ssrs PASS SNVs vs orthogonal-tools benchmark, per line (chr1-22, inside the benchmark bed). usage: python3 clairs_fp.py LINE..."""
import sys,gzip,bisect,statistics as s
G='/big8_disk/Google_somatic_data/benchmarking/orthogonal-tools-benchmark'
for L in sys.argv[1:]:
    V=f'/big8_disk/Somatic_calling/{L}/ClairS/v0.4.0-ssrs/output_PASS.vcf'
    T=f'{G}/vcfs/{L}_orthogonal-tools-benchmark_somatic-only.vcf.gz'; B=f'{G}/beds/{L}_orthogonal-tools-benchmark.bed'
    iv={}
    for l in open(B):
        f=l.split('\t'); iv.setdefault(f[0],[]).append((int(f[1]),int(f[2])))
    for c in iv: iv[c].sort()
    st={c:[a for a,_ in v] for c,v in iv.items()}
    def inb(c,p):
        if c not in iv: return False
        i=bisect.bisect_right(st[c],p-1)-1
        return i>=0 and p-1<iv[c][i][1]
    truth=set()
    for l in gzip.open(T,'rt'):
        if l[0]=='#': continue
        f=l.split('\t',8)
        if f[6]=='PASS' and len(f[3])==1 and len(f[4])==1: truth.add((f[0],int(f[1]),f[4]))
    tp=fp=out=0; fpaf=[]; tpaf=[]
    for l in open(V):
        if l[0]=='#': continue
        f=l.rstrip('\n').split('\t')
        if len(f[3])!=1 or len(f[4])!=1 or f[0] in ('chrX','chrY','chrM'): continue
        c,p=f[0],int(f[1])
        if not inb(c,p): out+=1; continue
        fmt=dict(zip(f[8].split(':'),f[9].split(':'))); af=float(fmt.get('AF','nan'))
        if (c,p,f[4]) in truth: tp+=1; tpaf.append(af)
        else: fp+=1; fpaf.append(af)
    q=sorted(fpaf); lo=sum(a<0.2 for a in fpaf)
    print(L,'TP',tp,'FP',fp,f'FP/TP {fp/max(tp,1):.4f}','outside-bed calls',out,f'medAF TP {s.median(tpaf):.2f} FP {s.median(fpaf):.2f}','FP AF<0.2',lo,f'({lo/max(tp,1):.4f} of TP)')
