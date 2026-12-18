#!/bin/bash
# usage: bash run.sh <set...>  (needs work/sc4/in made by base/arms.sh)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; H=$(dirname "$(readlink -f "$0")")
for s in "$@"; do for W in /bip8_disk/boyu114/autoexp_20261218_data/sets/$s/s*; do [ -s $W/kpath.tsv ] || echo $W; done; done | xargs -r -P 45 -I{} sh -c 'timeout 3000 python3 '$H'/kpath.py {} || echo FAIL {}'; echo done
