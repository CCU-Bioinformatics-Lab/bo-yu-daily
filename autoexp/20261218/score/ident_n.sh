#!/bin/bash
# usage: bash ident_n.sh <set...>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; H=$(dirname "$(readlink -f "$0")")
for s in "$@"; do for W in /bip8_disk/boyu114/autoexp_20261218_data/sets/$s/s*; do [ -s $W/ident_n.tsv ] || echo $W; done; done | xargs -r -P 45 -I{} python3 $H/ident_n.py {}; echo done
