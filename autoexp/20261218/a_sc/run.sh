#!/bin/bash
# usage: bash run.sh <tag> <M> <s> <f> <doublet> <set...>  -> a_sc/<tag>.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; H=$(dirname "$(readlink -f "$0")"); t=$1; export M=$2 S=$3 F=$4 DB=$5 H; shift 5
for x in "$@"; do for W in /bip8_disk/boyu114/autoexp_20261218_data/sets/$x/s*; do echo $x ${W##*/s}; done; done | xargs -P 40 -n 2 bash -c 'python3 $H/sc.py $0 $1 $M $S $F $DB' > $H/$t.txt; echo "done $t"
