#!/bin/bash
# M2b variants (ablation) on given tree dirs. env ARM, M2B_PI M2B_RATE M2B_R0 [M2B_VAFBB]. usage: bash run_b.sh <parallel> <dir>...
P=$1; shift; X=/bip8_disk/boyu114/main_work/autoexp/20261215
one() { W=$1; [ -s $W/${ARM}_map.nwk ] || A7_RV=4.72 A7_ARM=$ARM SC7_E=0.016 timeout 3600 python3 $X/m2/m2b.py $W 0.014 > $W/work/$ARM.log 2>&1 || echo $W m2bFAIL; }
export -f one; export X ARM M2B_VAFBB M2B_PI M2B_RATE M2B_R0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
printf '%s\n' "$@" | xargs -P $P -I{} bash -c 'one {}'
echo done
