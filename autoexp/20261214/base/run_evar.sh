#!/bin/bash
# T / epsilon stress: SC7 on tuning set ONT with E and eps scaled x0.5 / x1.5 (arms sc7_e05, sc7_e15). Data unchanged.
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/ont; Y=/bip8_disk/boyu114/main_work/autoexp/20261213b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 D Y
f() { W=$D/s$1; t=$2; case $t in e05) E=0.014; e=0.013;; e15) E=0.042; e=0.039;; esac
  [ -s $W/sc7_$t/sc7_map.nwk ] && return; mkdir -p $W/sc7_$t; ln -sfn $W/in $W/sc7_$t/in; mkdir -p $W/sc7_$t/work
  SC7_E=$E python3 $Y/r3/sc7_na.py $W/sc7_$t $e > $W/sc7_$t/work/sc7.log 2>&1
  cp $W/sc7_$t/sc7_map.tsv $W/sc7_${t}_map.tsv; cp $W/sc7_$t/sc7_map.nwk $W/sc7_${t}_map.nwk; }
export -f f
for t in e05 e15; do for s in $(seq 3001 3120); do echo $s $t; done; done | xargs -P 15 -n 2 bash -c 'f $0 $1'
echo done
