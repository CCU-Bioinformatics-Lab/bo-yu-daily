#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data
for n in 3 5; do I=$D/hg008type/c$n
  PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $I $B/run_try24_trunk_c$n 1001 1020 --fixrho 0.017 --rho-trunk
  PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $I $B/run_try24_global_c$n 1001 1020 --fixrho 0.017
  PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $I $B/run_try24_binom_c$n 1001 1020 --fixrho 0; done
echo try24 done
