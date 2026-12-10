#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data
for g in "hg008type/c3 t3 1001 1020" "hg008type/c5 t5 1001 1020" "leak_r0.006/c3 l06c3 951 970" "leak_r0.006/c5 l06c5 951 970" "leak_r0.012/c3 l12c3 951 970" "leak_r0.012/c5 l12c5 951 970"; do set -- $g
  PAR=20 bash $B/pyb.sh $B/precluster_leakmix.py $D/$1 $B/run_try25_lm_$2 $3 $4
  PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $D/$1 $B/run_try25_rho_$2 $3 $4 --fixrho 0.017
  PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $D/$1 $B/run_try25_bin_$2 $3 $4 --fixrho 0; done
python3 $B/precluster_leakmix.py /bip8_disk/boyu114/autoexp_20261208b_data/hcc1395_real/data_hp.tsv $B/run_try25_lm_hcc1395.tsv > $B/run_try25_lm_hcc1395.log 2>&1
python3 $B/precluster_leakmix.py /bip8_disk/boyu114/autoexp_20261208b_data/hg008_real/data_hp.tsv $B/run_try25_lm_hg008.tsv > $B/run_try25_lm_hg008.log 2>&1
echo try25 done
