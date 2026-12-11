#!/bin/bash
# T3 v2 with ESTIMATED CN (direction candidate D2): data_hp seg_* replaced by cncall LR (mode HP) or SR (mode NOHP) estimates,
# true clusters + haploclone MAP trees from TC/maps. usage: run_t3d.sh '<cell glob>' OUTTAG
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data; O=$D/t3d_$2.tsv; X=$D/t3d_work; mkdir -p $X
echo -e "cell\tfeat\tmode\tseed\tn_clusters\tone2one\tn_cons\tn_cons_true\ttopo_sum\ttopo_best\ttruth_in_sum\ttruth_in_best\thc_ok\tcomb_ok" > $O
one() { W=$1; CM=$2; f=$3; s=${f##*_s}; s=${s%.tsv}; c=$(basename $W); cov=${c#*_c}; cov=${cov%%_*}
  M=HP; [ $CM = SR ] && M=NOHP; T=$X/${c}_${CM}_$s.tsv
  python3 $C/cncall.py $W/in/in$s/data_hp.tsv $T $CM $cov 5 $((100000+s)) && \
  echo "$c	TC_$CM	$M	$(python3 $C/t3_tree2.py $T $f $W/in/in$s $M $s $W/TC/maps/r_s${s}_map.tsv $W/TC/maps/r_s${s}_map.nwk 2>/dev/null)"; rm -f $T; }
export -f one; export C X
for W in $D/$1; do for CM in LR SR; do for f in $W/TC/clusters/clusters_s*[0-9].tsv; do echo "$W $CM $f"; done; done; done | xargs -P 20 -L 1 bash -c 'one $0 $1 $2' >> $O
