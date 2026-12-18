#!/bin/bash
# Holdout H3 (PROTOCOL append): realistic noise, seeds 9481-9600; A7, M2b, then m2bv.
export M2B_PI=0.0084 M2B_RATE=0.442 M2B_R0=1.8
D=/bip8_disk/boyu114/autoexp_20261215_data/sets
bash autoexp/20261215/review/rv.sh hold3 9481 120 "--site-error-disp 2 --site-error-outlier-frac 0.013" so a7c m2b
ARM=m2bv M2B_VAFBB=1 bash autoexp/20261215/m2/run_bv.sh 40 $(ls -d $D/hold3/s9*)
echo done
