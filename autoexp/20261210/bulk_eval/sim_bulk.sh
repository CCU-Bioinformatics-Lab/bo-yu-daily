#!/bin/bash
# usage: sim_bulk.sh <bin> <out_prefix> <coverage> "<extra diplosim args>"   -> <out_prefix>_s{1,2,3}/
BIN=$1; OUT=$2; COV=$3; EXTRA=$4
for s in 1 2 3; do
  $BIN --n-clones 3 --n-snv 6000 --prop-truncal-snvs 0.7 --coverage $COV --min-tumour-purity 1 --max-tumour-purity 1 \
       --seed $((s*7919)) --out ${OUT}_s$s $EXTRA > /dev/null 2>&1 || echo "fail $OUT s$s"
done
