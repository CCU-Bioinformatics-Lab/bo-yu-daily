#!/bin/bash
# usage: bash run.sh <set...>; waits for job noise first (load)
H=$(dirname "$(readlink -f "$0")"); while [ ! -e $H/../jobs/noise.exit ]; do sleep 20; done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in "$@"; do for W in /bip8_disk/boyu114/autoexp_20261218_data/sets/$s/s*; do [ -s $W/kpath3.tsv ] || echo $W; done; done | xargs -r -P 50 -I{} sh -c 'timeout 5000 python3 '$H'/kpath3.py {} || echo FAIL {}'; echo done
