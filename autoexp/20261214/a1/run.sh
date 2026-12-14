#!/bin/bash
# A1 on a tuning setting: SC7 with size-preserving final labels (sizes = round(posterior sums)). arm 'a1'. usage: bash run.sh <set> <setting>
D=/bip8_disk/boyu114/autoexp_20261214_data/$1/$2; X=/bip8_disk/boyu114/main_work/autoexp/20261214
case $2 in ontbadf) E=0.016; e=0.014;; ontbad) E=0.029; e=0.027;; ont*) E=0.028; e=0.026;; pb*) E=0.006; e=0.004;; esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=$E A1_ARM=a1 D X e
seq 3001 3120 | xargs -P ${P:-15} -I{} bash -c '[ -s $D/s{}/a1_map.nwk ] || timeout 3600 python3 $X/a1/sc7lab_na.py $D/s{} $e > $D/s{}/work/a1.log 2>&1 || echo s{} FAIL'
echo done
