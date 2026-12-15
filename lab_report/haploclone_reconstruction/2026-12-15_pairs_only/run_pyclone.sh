#!/bin/bash
# PyClone-VI (PhyClone's recommended clustering step) on the same 50 trees as page 5/10 (20 kb, 5 SNV/Mb, seed 1 data in pairs/),
# compared with haploclone's HP pre-clustering (2026-12-15, user: 「幫我跑 phyclone 的分群程式看看，並和右邊的結果比較」).
# PyClone-VI from autoexp 20261211's venv, same call (-c 10 -r 10 --seed 1). Arms:
#   pvt_bb / pvt_b = total reads (data.tsv), beta-binomial / binomial
#   pvh_bb / pvh_b = own-HP counts (hp_counts.py: ref/alt on the SNV's HP, CN 1+0, normal 1), beta-binomial / binomial
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; O=$D/pairsonly_20261215/pyclone; H=$(dirname $(readlink -f $0))
PV=/bip8_disk/boyu114/autoexp_20261211_data/venv_pyclone/bin/pyclone-vi
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() { arm=$1; s=$2; I=$D/pairs/s$s/in; W=$O/s$s; mkdir -p $W; [ -s $W/$arm.tsv ] && return
  [ -s $W/in_hp.tsv ] || python3 -I $H/hp_counts.py $I/data_hp.tsv $W/in_hp.tsv
  case $arm in pvt_*) IN=$I/data.tsv;; pvh_*) IN=$W/in_hp.tsv;; esac
  case $arm in *_bb) DD=beta-binomial;; *_b) DD=binomial;; esac
  OMP_NUM_THREADS=1 $PV fit -i $IN -o $W/$arm.h5 -c 10 -d $DD -r 10 --seed 1 > $W/$arm.log 2>&1 &&
  $PV write-results-file -i $W/$arm.h5 -o $W/$arm.tsv >> $W/$arm.log 2>&1; }
export -f one; export D O H PV
for a in pvt_bb pvt_b pvh_bb pvh_b; do for s in $SEEDS; do echo $a $s; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _
echo done
