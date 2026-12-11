#!/bin/bash
# Main line, rho layer (PROTOCOL): diplosim --hp-rho 0.01 (cn-pairs branch binary diplosim_cn3), F1 gets --precluster-rho 0.01.
# Simulate into grid3/<cfg>, then filter alt=0 and run F0 F1 F1m2 into gridF/<cfg>.
declare -A CN=( [cn11]="" [cnmod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1"
  [cnloh]="--prop-pos-gained 0.1 --prop-pos-lost 0.3 --loss-events cnloh_A,cnloh_B"
  [cnwgd]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --clonal-wgd true" )
G=/bip8_disk/boyu114/autoexp_20261211_data
for O in 100 200; do for c in cn11 cnmod cnloh cnwgd; do for p in 0.3 0.5 0.7 0.9; do
  DSIM=$G/bin/diplosim_cn3 PAR=10 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_grid3.sh ${c}R_p${p}_o$O $O \
    "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]} --hp-rho 0.01" "NONE" > /dev/null
  HXF="--precluster-rho 0.01" PAR=10 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_filt2.sh $G/grid2/${c}R_p${p}_o$O $G/gridF/${c}R_p${p}_o$O $O
done; done; done
