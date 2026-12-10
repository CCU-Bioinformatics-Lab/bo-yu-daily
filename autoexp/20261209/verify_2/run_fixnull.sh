#!/bin/bash
B=autoexp/20261209; V=$B/verify_2; D=/bip8_disk/boyu114/autoexp_20261209_data; O=/bip8_disk/boyu114/autoexp_20261208b_data
for g in "$D/subcn_ceil/c3 subc3 851 870" "$D/subcn_ceil/c5 subc5 851 870" "$O/cn/HCC1395_c3 cnHCC 801 820"; do set -- $g
  PAR=20 bash $B/pyb.sh $V/precluster_mprior_fixnull.py $1 $V/fixnull_mp_$2 $3 $4; done
echo fixnull done
