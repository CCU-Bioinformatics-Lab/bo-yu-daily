#!/bin/bash
# Review supplementary experiments (challenges 2-4). M2b params fixed at the ref_so calibration.
export M2B_PI=0.0084 M2B_RATE=0.442 M2B_R0=1.8
R=autoexp/20261215/review; D=/bip8_disk/boyu114/autoexp_20261215_data/sets
# 3: noise misspecification (outlier frac 3% / 0.3%, rate 0.4; and 1.3% with rate 0.6)
bash $R/rv.sh rv_o3 5201 60 "--site-error-disp 2 --site-error-outlier-frac 0.03" so a7c m2 m2b
bash $R/rv.sh rv_o03 5301 60 "--site-error-disp 2 --site-error-outlier-frac 0.003" so a7c m2 m2b
bash $R/rv.sh rv_r6 5401 60 "--site-error-disp 2 --site-error-outlier-frac 0.013 --site-error-outlier-rate 0.5" so a7c m2 m2b
# 4: where pairs should weaken (M2 pairs vs no pairs; Gamma 6 noise as the main set)
RL=15000 bash $R/rv.sh rv_l15 5501 60 "--site-error-disp 6" rs m2 v_m2
DEN=1 bash $R/rv.sh rv_d1 5601 60 "--site-error-disp 6" rs m2 v_m2
# 2: A7 with stricter alpha (B 199) on detection designs and tune_so
for W in $D/c5_x0/s7* $D/c5_x0.93/s7* $D/c5_x0.85/s7* $D/tune_so/s3*; do echo $W; done | xargs -P 36 -I{} bash -c '[ -s {}/a7a005_map.nwk ] || A7_ALPHA=0.005 A7_B=199 A7_RV=4.72 A7_ARM=a7a005 SC7_E=0.016 OMP_NUM_THREADS=1 timeout 5400 python3 autoexp/20261215/review/a7alpha.py {} 0.014 > {}/work/a7a005.log 2>&1 || echo {} FAIL'
echo done
