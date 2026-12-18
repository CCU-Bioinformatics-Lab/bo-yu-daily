#!/bin/bash
# usage: bash run3.sh <tag> <M> <s> <f> <doublet> <arm> <set...>  -> a_sc/v3_<tag>.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; H=$(dirname "$(readlink -f "$0")"); t=$1; export A="$2 $3 $4 $5 $6" H; shift 6
for x in "$@"; do for W in /bip8_disk/boyu114/autoexp_20261218_data/sets/$x/s*; do echo $x ${W##*/s}; done; done | xargs -P 40 -n 2 bash -c 'python3 $H/sc3.py $0 $1 $A' > $H/v3_$t.txt
