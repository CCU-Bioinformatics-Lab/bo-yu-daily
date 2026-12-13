#!/bin/bash
# usage: bash run.sh <set_dir> <first_seed> <last_seed> [eps]   runs sc2.py on base_h1/h4/h5 (skips missing maps)
set -u; D=$1; F=$2; L=$3; EPS=${4:-0}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P=/bip8_disk/boyu114/main_work/autoexp/20261213b/sc2/sc2.py
for s in $(seq $F $L); do for h in 1 4 5; do [ -s $D/s$s/base_h${h}_map.nwk ] && echo "$D/s$s base_h$h"; done; done |
  xargs -P 20 -n 2 sh -c "python3 $P \$0 \$1 --eps $EPS" 
echo done
