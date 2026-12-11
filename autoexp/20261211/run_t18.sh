#!/bin/bash
# Surprise 4 probe: --prop-pos-second-cna 0 (no second CNA on a position -> multiplicity 1 or c only), cnmod and cnwgd, o200.
declare -A CN=( [cnmod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1" [cnwgd]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --clonal-wgd true --post-wgd-loss 0.3" )
G=/bip8_disk/boyu114/autoexp_20261211_data; A=/bip8_disk/boyu114/main_work/autoexp/20261211
for c in cnmod cnwgd; do for p in 0.3 0.5 0.7 0.9; do
  DSIM=$G/bin/diplosim_cn3 PAR=20 bash $A/run_grid3.sh ${c}S_p${p}_o200 200 "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]} --prop-pos-second-cna 0" "NONE" > /dev/null
  PAR=20 bash $A/run_filt.sh $G/grid2/${c}S_p${p}_o200 $G/gridF/${c}S_p${p}_o200 200
done; done
