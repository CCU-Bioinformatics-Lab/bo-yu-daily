#!/bin/bash
# Validation of rescue variant 2 on unseen seeds o300: F1u05 (50% unphased, no rescue) and F1s05 (binomial rescue).
G=/bip8_disk/boyu114/autoexp_20261211_data/gridF; A=/bip8_disk/boyu114/main_work/autoexp/20261211
for c in cn11 cnmod cnloh; do for p in 0.3 0.5 0.7 0.9; do
  PAR=20 bash $A/run_feat.sh $G/${c}_p${p}_o300 300 F1u05 "python3 $A/phase_drop.py 0.5" ""
  PAR=20 bash $A/run_feat.sh $G/${c}_p${p}_o300 300 F1s05 "python3 $A/phase_rescue2.py 0.5" ""
done; done
