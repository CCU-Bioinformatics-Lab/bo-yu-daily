#!/bin/bash
# 開場基線：(1) 三種 CN 取整 × subclonal CNA 調參 3／5 clone；(2) floor 版換 bootstrap seed 1、2 量雜訊；(3) 護欄四組
set -u
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; O=/bip8_disk/boyu114/autoexp_20261208b_data
HC=$D/bin/haploclone_seedoff; SC=autoexp/20261208b/score_clusters.py
for m in floor ceil round; do for n in 3 5; do
  bash $B/pre.sh $HC $D/subcn_$m/c$n $B/run_base_${m}_c$n 851 870
  python3 $SC $D/subcn_$m/c$n $B/run_base_${m}_c$n 851 870 $B/run_base_${m}_c$n/score.tsv > $B/run_base_${m}_c$n/score.txt 2>&1; done; done
for k in 1 2; do for n in 3 5; do
  HAPLOCLONE_PRECLUSTER_SEED=$k bash $B/pre.sh $HC $D/subcn_floor/c$n $B/run_noise${k}_floor_c$n 851 870
  python3 $SC $D/subcn_floor/c$n $B/run_noise${k}_floor_c$n 851 870 $B/run_noise${k}_floor_c$n/score.tsv > $B/run_noise${k}_floor_c$n/score.txt 2>&1; done; done
for g in "cn/HG008_c3 801 820" "cn/HCC1395_c3 801 820" "work5_hold 401 440"; do set -- $g; N=$(echo $1 | tr / _)
  bash $B/pre.sh $HC $O/$1 $B/run_guard_$N $2 $3; python3 $SC $O/$1 $B/run_guard_$N $2 $3 $B/run_guard_$N/score.tsv > $B/run_guard_$N/score.txt 2>&1; done
H=/bip8_disk/boyu114/autoexp_20261208_holdout/work
bash $B/pre.sh $HC $H $B/run_guard_hold3 101 120; python3 $SC $H $B/run_guard_hold3 101 120 $B/run_guard_hold3/score.tsv > $B/run_guard_hold3/score.txt 2>&1
echo base done
