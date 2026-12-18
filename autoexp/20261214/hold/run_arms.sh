#!/bin/bash
# Holdout H: A4 and A5 (frozen) on a holdout setting. usage: bash run_arms.sh <hbad|hbadf|hpb>
D=/bip8_disk/boyu114/autoexp_20261214_data/hold/$1; X=/bip8_disk/boyu114/main_work/autoexp/20261214
case $1 in hbad) E=0.029; e=0.027;; hbadf) E=0.016; e=0.014;; hpb) E=0.006; e=0.004;; esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=$E D X e
f() { W=$D/s$1; [ -s $W/in/pairs.tsv ] || { echo s$1 NODATA; return; }
  [ -s $W/a5_map.nwk ] || timeout 3600 python3 $X/a5/sc7cbsz_na.py $W $e > $W/work/a5.log 2>&1 || echo s$1 a5FAIL
  [ -s $W/a4_map.nwk ] || timeout 3600 python3 $X/a4/sc7cb_na.py $W $e > $W/work/a4.log 2>&1 || echo s$1 a4FAIL; }
export -f f
seq 9001 9120 | xargs -P ${P:-10} -I{} bash -c 'f {}'
echo done
