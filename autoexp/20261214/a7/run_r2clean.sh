#!/bin/bash
# A7 Rv=2 on ontbadf (true Rv 0), even seeds: does a conservative small Rv hurt clean data?
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/ontbadf; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=0.016 D X
f() { W=$D/s$1; r=$2; [ -s $W/a7r${r}_map.nwk ] || A7_RV=$r A7_ARM=a7r$r timeout 3600 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/a7r$r.log 2>&1 || echo s$1 r$r FAIL; }
export -f f
for r in 2; do for s in $(seq 3002 2 3120); do echo $s $r; done; done | xargs -P ${P:-8} -n 2 bash -c 'f $0 $1'
echo done
