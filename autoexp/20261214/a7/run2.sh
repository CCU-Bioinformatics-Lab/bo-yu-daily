#!/bin/bash
# A7 on ontsdf: arm a7 (Rv estimated, no labels) and a7g (Rv = 6, the simulated site-error-disp = what germline hets would measure)
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/ontsdf; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=0.016 D X
f() { W=$D/s$1
  [ -s $W/a7_map.nwk ] || timeout 3600 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/a7.log 2>&1 || echo s$1 a7FAIL
  [ -s $W/a7g_map.nwk ] || A7_RV=6 A7_ARM=a7g timeout 3600 python3 $X/a7/sc7od_na.py $W 0.014 > $W/work/a7g.log 2>&1 || echo s$1 a7gFAIL; }
export -f f
seq 3001 3120 | xargs -P ${P:-10} -I{} bash -c 'f {}'
echo done
