#!/bin/bash
# HG008 正常組織（N-P, ONT 41x）在 5 萬個 germline 雜合位點的 ref/alt 讀數（MAPQ ≥ 20、BQ ≥ 10）
D=/bip8_disk/boyu114/autoexp_20261209_data; S=$D/hg008_het_sites50k.tsv; BAM=/big8_disk/yungjen114/data/HG008/ONT/HG008-N-P.bam
awk 'BEGIN{OFS="\t"}{print $1,$2-1,$2}' $S > $D/hg008_het_sites50k.bed
samtools mpileup -q 20 -Q 10 -B -d 1000 -l $D/hg008_het_sites50k.bed $BAM 2>/dev/null > $D/hg008_np_pileup.txt
python3 - <<'PY'
import re
D='/bip8_disk/boyu114/autoexp_20261209_data'
alt={ (c,int(p)):(r,a) for c,p,r,a in (l.split() for l in open(f'{D}/hg008_het_sites50k.tsv')) }
out=open(f'{D}/hg008_np_het.tsv','w'); out.write('ref\talt\n'); n=0
for l in open(f'{D}/hg008_np_pileup.txt'):
    c,p,refb,dep,bases=l.split('\t')[:5]; k=(c,int(p))
    if k not in alt: continue
    b=re.sub(r'\^.','',bases).replace('$',''); b=re.sub(r'[+-](\d+)', lambda m:'\x00'+m.group(1), b)
    # drop indel sequences
    s=[];i=0
    while i<len(b):
        if b[i]=='\x00':
            j=i+1
            while j<len(b) and b[j].isdigit(): j+=1
            i=j+int(b[i+1:j]); continue
        s.append(b[i]); i+=1
    s=''.join(s); r=s.count('.')+s.count(','); a=s.upper().count(alt[k][1].upper())
    if r+a>0: out.write(f'{r}\t{a}\n'); n+=1
print('sites',n)
PY
python3 autoexp/20261208b/estimate_rho_germline.py $D/hg008_np_het.tsv
