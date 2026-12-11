#!/bin/bash
# Realistic all-on check: rho 0.01 (R configs) + 30% of SNVs fully unphased; F1 with --precluster-rho 0.01.
G=/bip8_disk/boyu114/autoexp_20261211_data/gridF; A=/bip8_disk/boyu114/main_work/autoexp/20261211
for O in 100 200; do for c in cn11R cnmodR cnlohR; do for p in 0.3 0.5 0.7 0.9; do
  PAR=20 bash $A/run_feat.sh $G/${c}_p${p}_o$O $O F1b03r "python3 $A/phase_block.py 0.3" "--precluster-rho 0.01"
done; done; done
