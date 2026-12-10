#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data
for r in 0 0.02 0.006 0.01 0.003; do PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $D/noise_r$r/c3 $B/run_try3_r${r}_c3 951 970 --rho-from-next; done
echo try3 done
