#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data
for r in 0.008 0.016; do for n in 3 5; do PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $D/siterho_$r/c$n $B/run_try10_r${r}_c$n 951 970 --fixrho $r --rho-per-cluster; done; done
echo try10 done
