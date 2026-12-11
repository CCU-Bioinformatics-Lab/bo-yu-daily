#!/bin/bash
# T3 v3 evaluation (no rebuild) with controls: modes HP, NOHP, DUMB (read-free), on features with maps/. usage: run_t3e.sh '<glob>' TAG "FEATS"
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data; O=$D/t3e_$2.tsv
echo -e "cell\tfeat\tmode\tseed\tn_clusters\tone2one\tn_cons\tn_cons_true\ttopo_sum\ttopo_best\ttruth_in_sum\ttruth_in_best\thc_ok\tcomb_ok\tcomb_exp" > $O
one() { W=$1; F=$2; M=$3; f=$4; s=${f##*_s}; s=${s%.tsv}; MM=$M; E=""; [ $M = DUMB ] && { MM=HP; E="DUMB=1"; }
  echo "$(basename $W)	$F	$M	$(env $E python3 $C/t3_tree3.py $W/in/in$s/data_hp.tsv $f $W/in/in$s $MM $s $W/$F/maps/r_s${s}_map.tsv $W/$F/maps/r_s${s}_map.nwk 2>/dev/null)"; }
export -f one; export C
for W in $D/$1; do for F in $3; do for M in HP NOHP DUMB; do
  case $F in TC) ;; *9*|F0b) [ $M = NOHP ] || continue ;; *8*) [ $M = NOHP ] && continue ;; esac
  for f in $W/$F/clusters/clusters_s*[0-9].tsv; do echo "$W $F $M $f"; done; done; done; done | xargs -P 20 -L 1 bash -c 'one $0 $1 $2 $3' >> $O
