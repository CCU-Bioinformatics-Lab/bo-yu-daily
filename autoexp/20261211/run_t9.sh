#!/bin/bash
for O in 200 300; do for c in cn11 cnmod cnloh cnwgd; do for p in 0.3 0.5 0.7 0.9; do
  PAR=20 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_ctrl.sh /bip8_disk/boyu114/autoexp_20261211_data/gridF/${c}_p${p}_o$O $O
done; done; done
