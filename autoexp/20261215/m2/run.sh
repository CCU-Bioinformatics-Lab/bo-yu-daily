#!/bin/bash
# M2 (site-aware bootstrap) on given seed dirs. usage: bash run.sh <parallel> <dir> [<dir> ...]   (each dir = one tree W)
P=$1; shift; X=/bip8_disk/boyu114/main_work/autoexp/20261215
one() { W=$1; [ -s $W/m2_map.nwk ] || A7_RV=4.72 A7_ARM=m2 SC7_E=0.016 timeout 3600 python3 $X/m2/m2.py $W 0.014 > $W/work/m2.log 2>&1 || echo $W m2FAIL; }
export -f one; export X OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
printf '%s\n' "$@" | xargs -P $P -I{} bash -c 'one {}'
echo done
