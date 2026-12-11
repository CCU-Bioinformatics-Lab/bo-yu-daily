#!/bin/bash
# T3 v2 evaluation only (no rebuild): cells whose feature dirs already have maps/ (runner v2/v3). HP mode for TC and *8*, NOHP for TC and *9* / F0b.
# usage: run_t3c.sh '<cell glob under data dir>' OUTTAG "FEATS"
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data; O=$D/t3c_$2.tsv
echo -e "cell\tfeat\tmode\tseed\tn_clusters\tone2one\tn_cons\tn_cons_true\ttopo_sum\ttopo_best\ttruth_in_sum\ttruth_in_best\thc_ok\tcomb_ok" > $O
one() { W=$1; F=$2; M=$3; f=$4; s=${f##*_s}; s=${s%.tsv}
  echo "$(basename $W)	$F	$M	$(python3 $C/t3_tree2.py $W/in/in$s/data_hp.tsv $f $W/in/in$s $M $s $W/$F/maps/r_s${s}_map.tsv $W/$F/maps/r_s${s}_map.nwk 2>/dev/null)"; }
export -f one; export C
for W in $D/$1; do for F in $3; do for M in HP NOHP; do
  case $F in TC) ;; *9*|F0b) [ $M = HP ] && continue ;; *8*) [ $M = NOHP ] && continue ;; esac
  for f in $W/$F/clusters/clusters_s*[0-9].tsv; do echo "$W $F $M $f"; done; done; done; done | xargs -P 20 -L 1 bash -c 'one $0 $1 $2 $3' >> $O
