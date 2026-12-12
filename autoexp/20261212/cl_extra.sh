#!/bin/bash
# more EXTCL features (autoexp 20261212). args: I O R F
I=$1; O=$2; R=$3; F=$4; C=/bip8_disk/boyu114/main_work/autoexp/20261212
KT=$(awk -F'\t' 'NR==FNR{if(FNR>1) k[$1]=1; next} FNR>1 && ($1 in k){c[$2]=1} END{print length(c)}' $I/data_hp.tsv $I/truth.tsv)
case $F in
  K8q) FIXK=$KT QUOTA=1 python3 $C/mclust8q.py $I/data_hp.tsv $O ;;      # B: true K, EM search, quota
  K8) FIXK=$KT python3 $C/mclust8q.py $I/data_hp.tsv $O ;;               # true K, EM search, MAP
  A8q) CRIT=aic QUOTA=1 python3 $C/mclust8q.py $I/data_hp.tsv $O ;;
  I8q) CRIT=icl QUOTA=1 python3 $C/mclust8q.py $I/data_hp.tsv $O ;;
  G8q|G8) s=$(basename $O .tsv); s=${s#clusters_s}; [ -s $I/data_hp_sig.tsv ] || python3 $C/addsig.py $I $s
       Q=""; [ $F = G8q ] && Q=1; SIG=1 QUOTA=$Q python3 $C/mclust8g.py $I/data_hp_sig.tsv $O ;;     # S1 signature term
  G8x) s=$(basename $O .tsv); s=${s#clusters_s}; [ -s $I/data_hp_sig.tsv ] || python3 $C/addsig.py $I $s
       python3 -c "
import csv,sys,random
r=list(csv.DictReader(open('$I/data_hp_sig.tsv'),delimiter='\t')); t=[x['mut96'] for x in r]; random.Random(1).shuffle(t)
w=csv.DictWriter(open('$R/x$s.tsv','w'),fieldnames=list(r[0].keys()),delimiter='\t',lineterminator='\n'); w.writeheader()
for x,y in zip(r,t): x['mut96']=y; w.writerow(x)"
       SIG=1 QUOTA=1 python3 $C/mclust8g.py $R/x$s.tsv $O ;;                                         # S1 control: shuffled types
  M8q|M8x) s=$(basename $O .tsv); s=${s#clusters_s}; MF=$I/data_hp_meth_${MSC:-0.045}${MPN:+_p$MPN}.tsv
       [ -s $MF ] || { python3 $C/addmeth.py $I $s ${MSC:-0.045} ${MSR:-0.15} ${MSS:-0.02} ${MPN:-1} && mv $I/data_hp_meth.tsv $MF && mv $I/meth_truth.tsv $I/meth_truth_${MSC:-0.045}${MPN:+_p$MPN}.tsv; }
       if [ $F = M8x ]; then python3 -c "
import csv,random
r=list(csv.DictReader(open('$MF'),delimiter='\t')); t=[(x['dmeth'],x['vmeth']) for x in r]; random.Random(1).shuffle(t)
w=csv.DictWriter(open('$R/x$s.tsv','w'),fieldnames=list(r[0].keys()),delimiter='\t',lineterminator='\n'); w.writeheader()
for x,y in zip(r,t): x['dmeth'],x['vmeth']=y; w.writerow(x)"; MF=$R/x$s.tsv; fi
       METH=1 QUOTA=1 python3 $C/mclust8m.py $MF $O ;;                                                 # M1 methylation term
esac
