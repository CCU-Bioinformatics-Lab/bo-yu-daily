#!/bin/bash
# Review challenge 5: M2 (Gamma Rv 3.86) and M2b (PI 0.0045, RATE 0.507, R0 0.73 from real labelled truncal; real/est_mix_real.txt) on the real HG008 ONT subsampled lab set. E 0.028, eps 0.026 as real/run.sh.
W=/bip8_disk/boyu114/autoexp_20261215_data/real/ont_sub700; Y=/bip8_disk/boyu114/main_work/autoexp/20261215
export OMP_NUM_THREADS=1 SC7_E=0.028 A7_RV=3.86
( [ -s $W/m2_map.nwk ] || A7_ARM=m2 timeout 14400 python3 $Y/m2/m2.py $W 0.026 > $W/work/m2.log 2>&1 ) &
( [ -s $W/m2b_map.nwk ] || A7_ARM=m2b M2B_PI=0.0045 M2B_RATE=0.507 M2B_R0=0.73 timeout 14400 python3 $Y/m2/m2b.py $W 0.026 > $W/work/m2b.log 2>&1 ) &
wait; echo done
