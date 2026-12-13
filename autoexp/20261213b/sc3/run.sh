#!/bin/bash
# usage: bash run.sh <set_dir> <seed list...>   runs sc3.py on each W=<set_dir>/s<seed>, 25 parallel; log -> stdout
set -u; D=$1; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in "$@"; do echo $D/s$s; done | xargs -P 25 -n 1 python3 /bip8_disk/boyu114/main_work/autoexp/20261213b/sc3/sc3.py
echo done
