#!/bin/bash
# usage: bash run.sh <set_dir> <eps> <seed list...>   runs sc6.py on each W=<set_dir>/s<seed>, 25 parallel; log -> stdout
set -u; D=$1; EPS=$2; shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in "$@"; do echo $D/s$s; done | xargs -P 25 -I{} python3 /bip8_disk/boyu114/main_work/autoexp/20261213b/sc6/sc6.py {} $EPS
echo done
