#!/bin/bash
# usage: one.sh <set> <seed dir> <prior>
D=/bip8_disk/boyu114/autoexp_runs/data/validation_20261223; o=/tmp/claude-1024/s/014075007456/scratchpad/vi_prior/$1_$2_$3; V=/bip8_disk/boyu114/miniforge3/envs/pyclone-vi/bin/pyclone-vi
export OMP_NUM_THREADS=1
$V fit -i $D/$1/$2/total.tsv -o $o.h5 -c 40 -r 100 -d binomial --seed 1 --mix-weight-prior $3 > $o.log 2>&1 && $V write-results-file -i $o.h5 -o $o.tsv >> $o.log 2>&1 || echo FAIL $1 $2 $3
