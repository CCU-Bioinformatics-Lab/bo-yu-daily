#!/bin/bash
# T3 v2: rebuild haploclone MAP trees (run_g2.sh keeps them) for cluster features FEATS (TC = true clusters; K<feat> = reuse <feat>),
# then t3_tree2.py (HP for TC / *8*, NOHP for *9*). usage: run_t3b.sh '<cell glob>' OUTTAG "FEATS"
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data
export EXTCL="bash $C/m1_cl.sh \$1 \$2 \$3"
for W in $D/${GRID:-m1}/$1; do c=$(basename $W); off=${c##*_o}; GRID=${GRID:-m1} COV=0 PAR=30 bash $C/run_g2.sh $c $off "unused" "$3"; done
O=$D/t3b_$2.tsv
echo -e "cell\tfeat\tmode\tseed\tn_clusters\tone2one\tn_cons\tn_cons_true\ttopo_sum\ttopo_best\ttruth_in_sum\ttruth_in_best\thc_ok\tcomb_ok" > $O
for W in $D/${GRID:-m1}/$1; do for F in $3; do for M in HP NOHP; do
  case $F in *9*) [ $M = HP ] && continue ;; K*8*) [ $M = NOHP ] && continue ;; esac
  for f in $W/$F/clusters/clusters_s*[0-9].tsv; do s=${f##*_s}; s=${s%.tsv}
    echo "$(basename $W)	$F	$M	$(python3 $C/t3_tree2.py $W/in/in$s/data_hp.tsv $f $W/in/in$s $M $s $W/$F/maps/r_s${s}_map.tsv $W/$F/maps/r_s${s}_map.nwk)"
  done; done; done; done >> $O
