#!/bin/bash
for c in cnwgd cnloh cnmod cn11; do for p in 0.3 0.5 0.7 0.9; do
  MC=mclust2.py FN=F1m2 PAR=10 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_f1mx2.sh /bip8_disk/boyu114/autoexp_20261211_data/grid/${c}_p${p}_o100 100
done; done
for p in 0.3 0.5 0.7 0.9; do
  MC=mclust2.py FN=F1m2 PAR=10 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_f1mx2.sh /bip8_disk/boyu114/autoexp_20261211_data/grid2/cnwgdL_p${p}_o100 100
done
