#!/bin/bash
# Main-line grid (PROTOCOL): 4 CN states x 4 purities x 3 seed groups, features F0 F1 F1i, rho 0.
declare -A CN=( [cn11]="" [cnmod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1"
  [cnloh]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --gain-events gain_A gain_B gain_both cnloh_A cnloh_B"
  [cnwgd]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --clonal-wgd true" )
for O in 100 200 300; do for c in cn11 cnmod cnloh cnwgd; do for p in 0.3 0.5 0.7 0.9; do
  PAR=20 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_grid.sh ${c}_p${p}_o$O $O "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]}"
done; done; done
