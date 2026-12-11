#!/bin/bash
# T3 short-read-like control: same seeds/trees at 40x (long read: F0b total, F1 all SNVs phased) and 100x
# (short read: F0b total; F1sr75 = 25% of SNVs phasable via nearby germline hets; F1sr50 = 50%). Truth is coverage-independent (DECISIONS 11-22).
declare -A CN=( [cn11]="" [cnmod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1"
  [submod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5" )
for O in 100 200; do for c in cn11 cnmod submod; do for p in 0.5 0.7; do
  GRID=t3 COV=40 PAR=15 bash /bip8_disk/boyu114/main_work/autoexp/20261211b/run_g2.sh ${c}_p${p}_c40_o$O $O "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]}" "F0b F1"
  GRID=t3 COV=100 PAR=15 bash /bip8_disk/boyu114/main_work/autoexp/20261211b/run_g2.sh ${c}_p${p}_c100_o$O $O "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]}" "F0b F1sr75 F1sr50 F1"
done; done; done
