#!/bin/bash
# A2: asymmetric VAF error SC7 on a tuning setting. arm 'a2' (W/a2_map.*). usage: bash run.sh <set> <setting>
D=/bip8_disk/boyu114/autoexp_20261214_data/$1/$2; X=/bip8_disk/boyu114/main_work/autoexp/20261214
case $2 in ont*) E=0.028; Bq=0.006; e=0.026;; pb*) E=0.006; Bq=0.0016; e=0.004;; esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=$E SC7_B=$Bq D X e
f() { W=$D/s$1; [ -s $W/a2_map.nwk ] && return; mkdir -p $W/a2 $W/a2/work; ln -sfn $W/in $W/a2/in
  timeout 3600 python3 $X/a2/sc7asym_na.py $W/a2 $e > $W/a2/work/sc7.log 2>&1 && cp $W/a2/sc7_map.tsv $W/a2_map.tsv && cp $W/a2/sc7_map.nwk $W/a2_map.nwk || echo s$1 FAIL; }
export -f f
seq ${S0:-3001} ${S1:-3120} | xargs -P ${P:-15} -I{} bash -c 'f {}'
echo done
