#!/bin/bash
G=/bip8_disk/boyu114/autoexp_20261211_data/gridF; A=/bip8_disk/boyu114/main_work/autoexp/20261211
for O in 200 300; do for c in cn11 cnmod cnloh; do for p in 0.3 0.5 0.7 0.9; do
  PAR=20 bash $A/run_feat.sh $G/${c}_p${p}_o$O $O F1t05 "python3 $A/phase_rescue3.py 0.5" ""
done; done; done
