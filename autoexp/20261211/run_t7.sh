#!/bin/bash
G=/bip8_disk/boyu114/autoexp_20261211_data
for O in 100 200 300; do for c in cnwgd cnloh cnmod cn11; do for p in 0.3 0.5 0.7 0.9; do
  until [ -s $G/grid/${c}_p${p}_o$O/F1i/score.tsv ]; do sleep 20; done
  PAR=20 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_filt.sh $G/grid/${c}_p${p}_o$O $G/gridF/${c}_p${p}_o$O $O
done; done; done
for p in 0.3 0.5 0.7 0.9; do PAR=20 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_filt.sh $G/grid2/cnwgdL_p${p}_o100 $G/gridF/cnwgdL_p${p}_o100 100; done
