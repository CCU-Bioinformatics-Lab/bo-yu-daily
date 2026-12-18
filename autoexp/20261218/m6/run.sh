#!/bin/bash
# usage: bash run.sh <parallel> <set...>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; H=$(dirname "$(readlink -f "$0")"); P=$1; shift
for s in "$@"; do for W in /bip8_disk/boyu114/autoexp_20261218_data/sets/$s/s*; do [ -s $W/kpath6.tsv ] || echo $W; done; done | xargs -r -P $P -I{} sh -c 'timeout 10000 python3 '$H'/m6.py {} > {}/work/m6.log 2>&1 || echo FAIL {}'; echo done
