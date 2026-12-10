#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data
for r in 0.02 0.01 0 0.006 0.003; do for n in 3 5; do PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $D/noise_r$r/c$n $B/run_try1_r${r}_c$n 951 970; done; done
echo try1 done
