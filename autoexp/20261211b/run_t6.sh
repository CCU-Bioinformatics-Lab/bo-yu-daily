#!/bin/bash
# T6 (outer_1 B): depth exchange rate. Thin t3 100x inputs to 40/50/60/70/80x; same clusterer F0m2 (total) and F1m2 (HP).
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; D=/bip8_disk/boyu114/autoexp_20261211b_data
for O in 100 200; do for c in cn11 cnmod submod; do for p in 0.5 0.7; do for d in 40 50 60 70 80; do
  S=$D/t3/${c}_p${p}_c100_o$O; W=$D/t6/${c}_p${p}_d${d}_o$O
  for s in $(seq $((O+1)) $((O+20))); do [ -s $W/in/in$s/data_hp.tsv ] || python3 $B/thin.py $S/in/in$s $W/in/in$s $d $s; done
  GRID=t6 PAR=15 bash $B/run_g2.sh ${c}_p${p}_d${d}_o$O $O "unused" "F0m2 F1m2"
done; done; done; done
