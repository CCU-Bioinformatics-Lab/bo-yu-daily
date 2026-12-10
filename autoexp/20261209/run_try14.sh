#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; O=/bip8_disk/boyu114/autoexp_20261208b_data; H=/bip8_disk/boyu114/autoexp_20261208_holdout/work; HC=$D/bin/haploclone_main; SC=autoexp/20261208b/score_clusters.py
for r in 0.01 0.02; do
for g in "$O/cn/HG008_c3 cnHG 801 820" "$O/cn/HCC1395_c3 cnHCC 801 820" "$H hold3 101 120" "$O/work5_hold w5 401 440" "$D/subcn_ceil/c3 subc3 851 870" "$D/subcn_ceil/c5 subc5 851 870"; do set -- $g
  OUT=$B/run_try14_r${r}_$2; bash $B/pre.sh $HC $1 $OUT $3 $4 --precluster-rho $r; python3 $SC $1 $OUT $3 $4 $OUT/score.tsv > $OUT/score.txt 2>&1; done; done
echo try14 done
