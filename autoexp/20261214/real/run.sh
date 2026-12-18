#!/bin/bash
# Real HG008 ONT lab set (real/build.py): SC7, A5, A7 (Rv 3.86 = labelled-truncal moment; Rv 2 conservative). E 0.028, eps 0.026 (G1).
W=/bip8_disk/boyu114/autoexp_20261214_data/real/ont_lab; X=/bip8_disk/boyu114/main_work/autoexp/20261214; Y=/bip8_disk/boyu114/main_work/autoexp/20261213b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=0.028
( [ -s $W/sc7_map.nwk ] || python3 $Y/r3/sc7_na.py $W 0.026 > $W/work/sc7.log 2>&1 ) &
( [ -s $W/a5_map.nwk ] || python3 $X/a5/sc7cbsz_na.py $W 0.026 > $W/work/a5.log 2>&1 ) &
( [ -s $W/a7r386_map.nwk ] || A7_RV=3.86 A7_ARM=a7r386 python3 $X/a7/sc7od_na.py $W 0.026 > $W/work/a7r386.log 2>&1 ) &
( [ -s $W/a7r2_map.nwk ] || A7_RV=2 A7_ARM=a7r2 python3 $X/a7/sc7od_na.py $W 0.026 > $W/work/a7r2.log 2>&1 ) &
wait; echo done
