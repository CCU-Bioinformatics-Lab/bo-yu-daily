#!/bin/bash
# Ablation of A7g on ontsdf (tuning, 120 trees), Rv = 6: arms ab_noboot, ab_nosize, ab_odonly (= SC7 + overdispersed VAF only).
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/ontsdf; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=0.016 A7_RV=6 D X
f() { W=$D/s$1; n=$2; [ -s $W/${n}_map.nwk ] || timeout 3600 python3 $X/abl/${n}_na.py $W 0.014 > $W/work/$n.log 2>&1 || echo s$1 $n FAIL; }
export -f f
for n in ab_odonly ab_noboot ab_nosize; do for s in $(seq 3001 3120); do echo $s $n; done; done | xargs -P ${P:-12} -n 2 bash -c 'f $0 $1'
echo done
