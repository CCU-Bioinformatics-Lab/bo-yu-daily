#!/bin/bash
G=/bip8_disk/boyu114/autoexp_20261211_data/gridF
for f in 0.2 0.5; do for c in cn11 cnmod cnloh; do for p in 0.3 0.5 0.7 0.9; do
  PAR=20 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_feat.sh $G/${c}_p${p}_o200 200 F1u${f/./} "python3 /bip8_disk/boyu114/main_work/autoexp/20261211/phase_drop.py $f" ""
done; done; done
