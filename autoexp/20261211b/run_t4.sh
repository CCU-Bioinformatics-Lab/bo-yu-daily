#!/bin/bash
# T4 multiplicity prior {1,c}: mclust3 (F1m3 HP / F0m3 total) vs mclust2 (F1m2 / F0m2), same trees.
# part 1: fresh grid t4 (cnmod, cnwgd, cnwgdL); part 2: reuse T1 grid in/ (submod, subloh, subwgd), adding F0m3 F1m3 only.
B=/bip8_disk/boyu114/main_work/autoexp/20261211b; export EXTCL="bash $B/t4_cl.sh \$1 \$2 \$3"
declare -A CN=( [cnmod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1" [cnwgd]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --clonal-wgd true"
  [cnwgdL]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --clonal-wgd true --post-wgd-loss 0.3" )
for O in 100 200; do for c in cnmod cnwgd cnwgdL; do for p in 0.3 0.5 0.7 0.9; do
  GRID=t4 PAR=15 bash $B/run_g2.sh ${c}_p${p}_o$O $O "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]}" "F0m2 F1m2 F0m3 F1m3"
done; done; done
until [ $(grep -c "^done" /bip8_disk/boyu114/main_work/autoexp/20261211b/jobs/t1_grid.log) -ge 36 ]; do sleep 30; done
for O in 100 200; do for c in submod subloh subwgd; do for p in 0.3 0.5 0.7 0.9; do
  GRID=grid PAR=15 bash $B/run_g2.sh ${c}_p${p}_o$O $O "unused" "F0m3 F1m3"
done; done; done
