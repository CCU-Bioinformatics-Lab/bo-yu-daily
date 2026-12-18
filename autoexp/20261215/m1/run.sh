#!/bin/bash
# M1 on a set (data from base/run.sh). usage: bash run.sh <set> <seed0> [parallel]
set -u
S=$1; S0=$2; P=${3:-20}; D=/bip8_disk/boyu114/autoexp_20261215_data/sets; X=/bip8_disk/boyu114/main_work/autoexp/20261215
one() { W=$D/$S/s$1; [ -s $W/m1_map.nwk ] || A7_RV=4.72 A7_ARM=m1 SC7_E=0.016 timeout 3600 python3 $X/m1/m1.py $W 0.014 > $W/work/m1.log 2>&1 || echo s$1 m1FAIL; }
export -f one; export D S X OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
seq $S0 $(( S0 + 119 )) | xargs -P $P -I{} bash -c 'one {}'
echo done
