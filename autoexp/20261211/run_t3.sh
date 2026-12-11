#!/bin/bash
for c in cnwgd cnloh cnmod cn11; do for p in 0.3 0.5 0.7 0.9; do
  PAR=15 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_f1m.sh /bip8_disk/boyu114/autoexp_20261211_data/grid/${c}_p${p}_o100 100
done; done
