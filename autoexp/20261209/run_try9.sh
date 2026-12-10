#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data
for r in 0.008 0.016; do r2=$(python3 -c "print($r*2)"); for n in 3 5; do I=$D/siterho_$r/c$n
  PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $I $B/run_try9_hv1_r${r}_c$n 951 970 --fixrho $r
  PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $I $B/run_try9_hv2_r${r}_c$n 951 970 --fixrho $r2
  PAR=20 bash $B/pyb.sh $B/precluster_jointrho.py $I $B/run_try9_tot_r${r}_c$n 951 970 --fixrho $r --total; done; done
echo try9 done
