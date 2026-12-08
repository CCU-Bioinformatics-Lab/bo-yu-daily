import gzip, glob, collections, sys, re
import pysam
S=sys.argv[1]
FA=pysam.FastaFile('/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta')
CH={f'chr{i}' for i in list(range(1,23))+['X']}
CL=['2D6','2E6','3E4','SC14','SC24','SC28','SC6','SC9']
comp=str.maketrans('ACGT','TGCA')
def ctx(c,p,r,a):
    tri=FA.fetch(c,p-2,p+1).upper()
    if tri[1]!=r or 'N' in tri: return None
    if r in 'GA':
        tri=tri.translate(comp)[::-1]; r=r.translate(comp); a=a.translate(comp)
    return f'{tri[0]}[{r}>{a}]{tri[2]}'
# raw clone calls
raw=collections.defaultdict(dict)
for cl in CL:
    f=glob.glob(f'/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones/*/{cl}/*/analysis/GRCh38/*/*/small_variants/HG008T-{cl}.deepsomatic.vcf.gz')[0]
    for l in gzip.open(f,'rt'):
        if l[0]=='#': continue
        t=l.split('\t',10)
        if t[6]!='PASS' or t[0] not in CH or len(t[3])!=1 or len(t[4])!=1: continue
        fk=t[8].split(':'); fv=t[9].strip().split(':'); d=dict(zip(fk,fv))
        raw[(t[0],int(t[1]),t[3],t[4])][cl]=(float(d['VAF']),float(t[5]))
# class table
cls={}
for l in open('/bip8_disk/boyu114/main_work/lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_classes_vaf0.25_qual20.tsv'):
    t=l.rstrip('\n').split('\t')
    if t[0]=='chrom': continue
    cls[(t[0],int(t[1]),t[2],t[3])]=(t[4],t[5])
TREE={'2D6,2E6,3E4,SC14,SC24,SC28,SC6,SC9':'truncal','2D6,2E6,SC14,SC24,SC28,SC6,SC9':'node_not3E4','2D6,2E6,SC14,SC24,SC28,SC9':'node_not3E4_SC6','SC14,SC24,SC28,SC9':'node_SC14_28_24_9','2D6,2E6':'node_2D6_2E6','SC14,SC28':'node_SC14_28','SC24,SC9':'node_SC24_9'}
# Task1 groups
grp=collections.defaultdict(list)
for k,(pat,c) in cls.items():
    if c=='truncal': g='truncal'
    elif c=='private': g='private'
    elif c in('shared_clean','shared_absent_in_loh'): g='shared_branch'
    elif c=='shared_lost': g='shared_lost'
    else: continue
    grp[g].append(k)
    if c=='private': grp['private_'+pat].append(k)
    if c=='truncal' or c=='private': pass
ch=['A','C','G','T']; muts=['C>A','C>G','C>T','T>A','T>C','T>G']
rows=[f'{a}[{m}]{b}' for m in muts for a in ch for b in ch]
out=open(f'{S}/spectra.tsv','w'); names=sorted(grp)
mat={}
for g in names:
    cnt=collections.Counter(x for x in (ctx(*k) for k in grp[g]) if x); mat[g]=cnt
out.write('context\t'+'\t'.join(names)+'\n')
for r in rows: out.write(r+'\t'+'\t'.join(str(mat[g][r]) for g in names)+'\n')
out.close()
# Task2
pp={'2D6':12,'2E6':11,'3E4':7,'SC14':13,'SC24':8,'SC28':7,'SC6':15,'SC9':13}
o=open(f'{S}/private_per_clone.tsv','w'); o.write('clone\tbatch\tpostpick\tprivate_table\traw_private_all\traw_private_q20\traw_private_vaf_lt0.25_q20\traw_private_vaf0.25_0.4_q20\traw_private_vaf_ge0.4_q20\tmedian_vaf_table_private\tmedian_vaf_truncal\n')
import statistics as st
for cl in CL:
    tp=[raw[k][cl][0] for k,(pat,c) in cls.items() if c=='private' and pat==cl]
    tt=[raw[k][cl][0] for k,(pat,c) in cls.items() if c=='truncal']
    rp=[v[cl] for k,v in raw.items() if list(v)==[cl]]
    q=[x for x in rp if x[1]>=20]
    o.write(f"{cl}\t{'p14' if cl in('2D6','2E6','3E4') else 'p19'}\t{pp[cl]}\t{len(tp)}\t{len(rp)}\t{len(q)}\t{sum(x[0]<0.25 for x in q)}\t{sum(0.25<=x[0]<0.4 for x in q)}\t{sum(x[0]>=0.4 for x in q)}\t{st.median(tp):.3f}\t{st.median(tt):.3f}\n")
    # VAF histogram
    h=collections.Counter(min(int(x[0]*10),9) for x in q)
    print(cl,'raw private q20 VAF hist (0.1 bins):',[h[i] for i in range(10)])
o.close()
# Task3
def bulk(path,passonly,name):
    c=collections.Counter(); n=0; matched_raw=0; ctot=collections.Counter()
    for l in gzip.open(path,'rt'):
        if l[0]=='#': continue
        t=l.split('\t',8)
        if t[0] not in CH or len(t[3])!=1 or (passonly and t[6]!='PASS'): continue
        for a in t[4].split(','):
            if len(a)!=1: continue
            n+=1; k=(t[0],int(t[1]),t[3],a)
            if k in cls:
                pat,cc=cls[k]; c[(cc,TREE.get(pat,'private' if cc=='private' else 'other_pattern'))]+=1
            elif k in raw:
                c[('not_in_table_weak_or_filtered','-')]+=1
            else: c[('none','-')]+=1
    print('==',name,'bulk SNVs',n)
    for kk,v in sorted(c.items(),key=lambda x:-x[1]): print(f'  {kk[0]}\t{kk[1]}\t{v}')
D='/big8_disk/yungjen114/data/HG008'
bulk(f'{D}/NIST/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_tumorvariants.vcf.gz',False,'NIST_tumorvariants')
bulk(f'{D}/PacBio/DeepSomatic_TO_v1_8_0/output.vcf.gz',True,'PacBio_DeepSomatic_TO_PASS')
bulk(f'{D}/PacBio/ClairS_TO_ssrs_v0_4_4/snv_HG008-T.vcf.gz',True,'PacBio_ClairS_TO_ssrs_PASS')
# counts of raw union
print('raw union SNVs',len(raw),'table',len(cls))
