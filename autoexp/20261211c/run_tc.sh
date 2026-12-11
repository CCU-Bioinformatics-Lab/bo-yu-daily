#!/bin/bash
# TC: true clusters -> haploclone tree (baseline for tree shape) on existing cells (inputs reused; no re-simulation), then T3 on TC.
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data
export EXTCL="bash $C/m1_cl.sh \$1 \$2 \$3" GRID=m1
for W in $D/m1/${1:-*}; do c=$(basename $W); off=${c##*_o}; COV=0 PAR=20 bash $C/run_g.sh $c $off "unused" "TC"; done
echo -e "cell\tfeat\tmode\tseed\tn_clusters\tone2one\tn_cons\tn_cons_true\ttopo_sum\ttopo_best\ttruth_in_sum\ttruth_in_best" > $D/t3_tc_${2:-all}.tsv
for W in $D/m1/${1:-*}; do for M in HP NOHP; do for f in $W/TC/clusters/clusters_s*[0-9].tsv; do s=${f##*_s}; s=${s%.tsv}
  echo "$(basename $W)	TC	$M	$(python3 $C/t3_tree.py $W/in/in$s/data_hp.tsv $f $W/in/in$s $M $s)"; done; done; done >> $D/t3_tc_${2:-all}.tsv
