#!/bin/bash
D=/bip8_disk/boyu114/autoexp_20261214_data/tune/ontbadf80; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=0.016 D X
seq 3001 3120 | xargs -P 6 -I{} bash -c '[ -s $D/s{}/a5_map.nwk ] || timeout 3600 python3 $X/a5/sc7cbsz_na.py $D/s{} 0.014 > $D/s{}/work/a5.log 2>&1 || echo s{} FAIL'
echo done
