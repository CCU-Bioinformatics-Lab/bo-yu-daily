#!/bin/bash
# T3 v3 with ESTIMATED CN on RD holdout (D2 in honest arena): true clusters + haploclone MAP (TC/maps); seg_* from cncall LR (mode HP)
# or SR (mode NOHP); DUMB control on LR CN. No file deletion (estimated tables kept in t3f_work/). usage: run_t3f.sh '<glob under data dir>' TAG
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data; O=$D/t3f_$2.tsv; X=$D/t3f_work; mkdir -p $X
echo -e "cell\tfeat\tmode\tseed\tn_clusters\tone2one\tn_cons\tn_cons_true\ttopo_sum\ttopo_best\ttruth_in_sum\ttruth_in_best\thc_ok\tcomb_ok\tcomb_exp" > $O
one() { W=$1; CM=$2; MD=$3; f=$4; s=${f##*_s}; s=${s%.tsv}; c=$(basename $W); cov=${c#*_c}; cov=${cov%%_*}; T=$X/${c}_${CM}_$s.tsv
  [ -s $T ] || python3 $C/cncall.py $W/in/in$s/data_hp.tsv $T $CM $cov 5 $((100000+s))
  MM=$MD; E=""; [ $MD = DUMB ] && { MM=HP; E="DUMB=1"; }
  echo "$c	TC_$CM	$MD	$(env $E python3 $C/t3_tree3.py $T $f $W/in/in$s $MM $s $W/TC/maps/r_s${s}_map.tsv $W/TC/maps/r_s${s}_map.nwk 2>/dev/null)"; }
export -f one; export C X
for W in $D/$1; do for f in $W/TC/clusters/clusters_s*[0-9].tsv; do echo "$W LR HP $f"; echo "$W SR NOHP $f"; echo "$W LR DUMB $f"; done; done | xargs -P 20 -L 1 bash -c 'one $0 $1 $2 $3' >> $O
