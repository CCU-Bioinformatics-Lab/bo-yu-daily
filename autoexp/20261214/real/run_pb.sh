#!/bin/bash
# Real HG008 PacBio lab set (real/build_any.py): SC7, A5, A7 (Rv 58.14 = PacBio labelled-truncal moment). E 0.006, eps 0.004.
W=/bip8_disk/boyu114/autoexp_20261214_data/real/pb_lab; X=/bip8_disk/boyu114/main_work/autoexp/20261214; Y=/bip8_disk/boyu114/main_work/autoexp/20261213b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SC7_E=0.006
( [ -s $W/sc7_map.nwk ] || python3 $Y/r3/sc7_na.py $W 0.004 > $W/work/sc7.log 2>&1 ) &
( [ -s $W/a5_map.nwk ] || python3 $X/a5/sc7cbsz_na.py $W 0.004 > $W/work/a5.log 2>&1 ) &
( [ -s $W/a7ref_map.nwk ] || A7_RV=58.14 A7_ARM=a7ref python3 $X/a7/sc7od_na.py $W 0.004 > $W/work/a7ref.log 2>&1 ) &
wait; echo done
