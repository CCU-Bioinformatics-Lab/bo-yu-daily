#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; O=/bip8_disk/boyu114/autoexp_20261208b_data; H=/bip8_disk/boyu114/autoexp_20261208_holdout/work
for g in "$O/cn/HCC1395_c3 cnHCC 801 820" "$O/cn/HG008_c3 cnHG 801 820" "$D/subcn_ceil/c3 subc3 851 870" "$D/subcn_ceil/c5 subc5 851 870" "$H hold3 101 120"; do set -- $g
  PAR=20 bash $B/pyb.sh $B/precluster_mprior.py $1 $B/run_try7_mp_$2 $3 $4
  PAR=20 bash $B/pyb.sh $B/precluster_mprior.py $1 $B/run_try7_c1_$2 $3 $4 --only-c1; done
echo try7 done
