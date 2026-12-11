#!/bin/bash
# T3 driver: for each cell, feature (clusters) and seed: t3_tree.py with MODE HP for *8 features, NOHP for *9.
# usage: t3_run.sh '<cell glob>' OUT.tsv
C=/bip8_disk/boyu114/main_work/autoexp/20261211c
echo -e "cell\tfeat\tmode\tseed\tn_clusters\tone2one\tn_cons\tn_cons_true\ttopo_sum\ttopo_best\ttruth_in_sum\ttruth_in_best" > $2
for W in $1; do for F in T8 T9 L8 L9 S8 S9; do [ -d $W/$F/clusters ] || continue
  M=HP; [ ${F:1} = 9 ] && M=NOHP
  for f in $W/$F/clusters/clusters_s*[0-9].tsv; do s=${f##*_s}; s=${s%.tsv}
    echo "$(basename $W)	$F	$M	$(python3 $C/t3_tree.py $W/in/in$s/data_hp.tsv $f $W/in/in$s $M $s)"
  done; done; done >> $2
