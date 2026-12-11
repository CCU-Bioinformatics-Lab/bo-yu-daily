#!/bin/bash
G=/bip8_disk/boyu114/autoexp_20261211_data/gridF; A=/bip8_disk/boyu114/main_work/autoexp/20261211
for f in 0.3 0.5; do for c in cn11 cnmod cnloh; do for p in 0.3 0.5 0.7 0.9; do
  PAR=20 bash $A/run_feat.sh $G/${c}_p${p}_o200 200 F1b${f/./} "python3 $A/phase_block.py $f" ""
done; done; done
