#!/bin/bash
# Validation of F1m2 on held-out seed groups o200, o300 (all CN x purity); waits for the main grid inputs.
for O in 200 300; do for c in cnwgd cnloh cnmod cn11; do for p in 0.3 0.5 0.7 0.9; do
  W=/bip8_disk/boyu114/autoexp_20261211_data/grid/${c}_p${p}_o$O
  until [ -s $W/F1i/score.tsv ]; do sleep 20; done
  MC=mclust2.py FN=F1m2 PAR=12 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_f1mx2.sh $W $O
done; done; done
