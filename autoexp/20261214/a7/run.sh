#!/bin/bash
# A4 (SC7 + consistent bootstrap) on a tuning setting; E/eps per setting as SC7. arm 'a7'. usage: bash run.sh <setting>
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/$1; X=/bip8_disk/boyu114/main_work/autoexp/20261214
case $1 in ont) E=0.028; e=0.026;; ontbad) E=0.029; e=0.027;; ontbadf|ontlo|ontfull|ontsdf) E=0.016; e=0.014;; pb|pbfull) E=0.006; e=0.004;; esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=$E D X e
seq 3001 3120 | xargs -P ${P:-12} -I{} bash -c '[ -s $D/s{}/a7_map.nwk ] || timeout 3600 python3 $X/a7/sc7od_na.py $D/s{} $e > $D/s{}/work/a7.log 2>&1 || echo s{} FAIL'
echo done
