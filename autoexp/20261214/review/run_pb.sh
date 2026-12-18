#!/bin/bash
# PacBio guard (description only; holdout H already used): A7 (Rv 4.72, E 0.006, eps 0.004) on hold/hpb (PacBio-like full-read, no site variation).
D=/bip8_disk/boyu114/autoexp_20261214_data/hold/hpb; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=0.006 A7_RV=4.72 A7_ARM=a7c D X
seq 9001 9120 | xargs -P ${P:-6} -I{} bash -c '[ -s $D/s{}/a7c_map.nwk ] || timeout 3600 python3 $X/a7/sc7od_na.py $D/s{} 0.004 > $D/s{}/work/a7c.log 2>&1 || echo s{} FAIL'
echo done
