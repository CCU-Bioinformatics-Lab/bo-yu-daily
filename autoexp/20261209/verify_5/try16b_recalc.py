# 重算嘗試 16 校準：假群出現格點數、真 subclone 被找到格點數（中心法，及多數決一對一法）
import re, csv, collections, sys
from scipy.stats import beta
B='autoexp/20261209/run_try16b'; D='/bip8_disk/boyu114/autoexp_20261209_data'
G=['0.006','0.007','0.008','0.009','0.010','0.011','0.012','0.013','0.014']
def cp(k,n,a=0.05): return (beta.ppf(a/2,k,n-k+1) if k>0 else 0.0, beta.ppf(1-a/2,k+1,n-k) if k<n else 1.0)
SCALE=float(sys.argv[1]) if len(sys.argv)>1 else 0.977
GAP=float(sys.argv[2]) if len(sys.argv)>2 else 0.03
fake_pts=[]; fake_info=[]; sub_pts=[]; sub_maj=[]; sub_info=[]
for r in ['0.006','0.012']:
  for s in range(951,961):
    IN=f'{D}/leak_r{r}/c3/in{s}'
    tt=list(csv.DictReader(open(f'{IN}/truth_tree.tsv'),delimiter='\t'))
    ccf={t['clone']:float(t['true_ccf']) for t in tt}
    trunk=[t['clone'] for t in tt if t['parent']=='root'][0]
    tru={x['mutation_id']:x['clone'] for x in csv.DictReader(open(f'{IN}/truth.tsv'),delimiter='\t')}
    nsnv=collections.Counter(tru.values())
    fakes=[]; found=collections.Counter(); foundmaj=collections.Counter()
    for g in G:
      m=re.search(r'haplotype VAF \[([^\]]*)\], sizes \[([^\]]*)\]',open(f'{B}/l{r}_s{s}_g{g}.log').read())
      cen=[float(x) for x in m.group(1).split(',')]; siz=[int(x) for x in m.group(2).split(',')]
      for c,z in zip(cen,siz):
        if min(abs(c-SCALE*v) for v in ccf.values())>0.05: fakes.append((c,g,z))
      for k,v in ccf.items():
        if k==trunk: continue
        if any(abs(c-SCALE*v)<=0.05 for c in cen): found[k]+=1
      # 多數決：真 clone k 的 SNV 多數所在群，且該群的多數真 clone 也是 k
      cl={x['mutation_id']:x['cluster_id'] for x in csv.DictReader(open(f'{B}/l{r}_s{s}_g{g}.precluster.tsv'),delimiter='\t')}
      by=collections.defaultdict(collections.Counter)
      for mid,c in cl.items(): by[c][tru[mid]]+=1
      for k in ccf:
        if k==trunk: continue
        tot=sum(by[c][k] for c in by)
        best=max(by, key=lambda c: by[c][k])
        if by[best].most_common(1)[0][0]==k: foundmaj[k]+=1
    # 跨格點串接假群
    fakes.sort(); grp=[]
    for f in fakes:
      if grp and f[0]-grp[-1][-1][0]<=GAP: grp[-1].append(f)
      else: grp.append([f])
    for q in grp:
      pts=len(set(x[1] for x in q)); fake_pts.append(pts); fake_info.append((r,s,round(min(x[0] for x in q),3),round(max(x[0] for x in q),3),pts,min(x[2] for x in q),max(x[2] for x in q)))
    for k,v in ccf.items():
      if k==trunk: continue
      sub_pts.append(found[k]); sub_maj.append(foundmaj[k]); sub_info.append((r,s,k,v,nsnv[k],found[k],foundmaj[k]))
n=len(fake_pts); k=sum(p<=3 for p in fake_pts)
print(f'scale {SCALE} gap {GAP}: fake clusters {n}, <=3 pts {k} ({k/n:.2f}) 95%CI {cp(k,n)[0]:.2f}-{cp(k,n)[1]:.2f}')
n2=len(sub_pts); k2=sum(p>=4 for p in sub_pts)
print(f'true subclones {n2}, found >=4 pts (center) {k2} ({k2/n2:.3f}) 95%CI {cp(k2,n2)[0]:.2f}-{cp(k2,n2)[1]:.2f}')
k3=sum(p>=4 for p in sub_maj); print(f'  found >=4 pts (majority one-to-one) {k3} ({k3/n2:.3f}) CI {cp(k3,n2)[0]:.2f}-{cp(k3,n2)[1]:.2f}')
k4=sum(p<=3 for p in sub_pts); print(f'  true subclones <=3 pts (center) {k4}/{n2} = {k4/n2:.3f}')
print('fake groups (leak,seed,cmin,cmax,pts,size_min,size_max):'); [print(' ',x) for x in fake_info]
print('subclones (leak,seed,clone,ccf,nsnv,pts_center,pts_majority):'); [print(' ',x) for x in sub_info]
