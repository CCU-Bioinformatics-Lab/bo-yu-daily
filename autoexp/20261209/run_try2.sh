#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data
for n in 3 5; do PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $D/subcn_ceil/c$n $B/run_try2_proto_c$n 851 870 --fixrho 0
  PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $D/subcn_ceil/c$n $B/run_try2_hpz_c$n 851 870 --fixrho 0 --hpz 2; done
echo try2 done
