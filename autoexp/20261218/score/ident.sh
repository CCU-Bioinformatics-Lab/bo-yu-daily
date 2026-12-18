#!/bin/bash
# usage: bash ident.sh <set>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; H=$(dirname "$(readlink -f "$0")")
for W in /bip8_disk/boyu114/autoexp_20261218_data/sets/$1/s*; do [ -s $W/ident.tsv ] || echo $W; done | xargs -r -P 45 -I{} python3 $H/ident.py {}; echo "done $1"
