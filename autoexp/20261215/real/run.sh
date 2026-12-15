#!/bin/bash
# Real HG008 ONT lab set, truncal subsampled to 700 (real/subsample.py, seed 1): A7 (Rv 3.86 = labelled-truncal moment, ONT), E 0.028, eps 0.026 (as autoexp/20261214/real/run.sh).
W=/bip8_disk/boyu114/autoexp_20261215_data/real/ont_sub700; X=/bip8_disk/boyu114/main_work/autoexp/20261214
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=0.028
[ -s $W/a7r386_map.nwk ] || A7_RV=3.86 A7_ARM=a7r386 timeout 14400 python3 $X/a7/sc7od_na.py $W 0.026 > $W/work/a7r386.log 2>&1
echo done
