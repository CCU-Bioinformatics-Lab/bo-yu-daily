#!/bin/bash
# M1s: rerun the M1 tuning cells (inputs reused) with multi-start clusterers (SURPRISES 3): T8s L8s S8s T9s L9s S9s + F0b.
C=/bip8_disk/boyu114/main_work/autoexp/20261211c; D=/bip8_disk/boyu114/autoexp_20261211c_data
export EXTCL="bash $C/m1_cl.sh \$1 \$2 \$3" GRID=m1 LMB=5
for W in $D/m1/*_c100_* $D/m1/E5_c200_*; do c=$(basename $W); cov=${c#*_c}; cov=${cov%%_*}; COV=$cov PAR=30 bash $C/run_g.sh $c 100 "unused" "T8s L8s S8s T9s L9s S9s F0b"; done
