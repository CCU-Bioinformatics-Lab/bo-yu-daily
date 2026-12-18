#!/bin/bash
# usage: bash ident2.sh <set...>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; H=$(dirname "$(readlink -f "$0")")
for s in "$@"; do for W in /bip8_disk/boyu114/autoexp_20261218_data/sets/$s/s*; do [ -s $W/ident2.tsv ] || echo $W; done; done | xargs -r -P 30 -I{} python3 $H/ident2.py {}; echo done
