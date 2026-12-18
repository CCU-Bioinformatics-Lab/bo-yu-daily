#!/bin/bash
# usage: bash run.sh <parallel> <dir>...   -> W/k_m4.txt
export SC7_E=0.016 A7_RV=1.8 A7_ARM=m4 M2B_PI=0.0084 M2B_RATE=0.442 M2B_R0=1.8 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; export H=$(dirname "$(readlink -f "$0")"); P=$1; shift
one(){ W=$1; [ -s $W/k_m4.txt ] && return; timeout 7000 python3 $H/m4.py $W 0.014 > $W/work/m4.log 2>&1 && tail -n +2 $W/m4_map.tsv | cut -f2 | sort -u | wc -l > $W/k_m4.txt || echo "FAIL $W"; }
export -f one; printf '%s\n' "$@" | xargs -P $P -I{} bash -c 'one {}'; echo done
