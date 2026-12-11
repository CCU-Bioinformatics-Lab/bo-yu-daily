#!/bin/bash
# T1 (subclonal CN, random trees) + T2 (subclonal WGD): 3 scenarios x 4 purities x seed groups o100 o200 o300.
declare -A CN=( [submod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5"
  [subloh]="--prop-pos-gained 0.1 --prop-pos-lost 0.3 --loss-events cnloh_A,cnloh_B --prop-gained-truncal 0.5 --prop-lost-truncal 0.5"
  [subwgd]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --subclonal-wgd true" )
for O in 100 200 300; do for c in submod subloh subwgd; do for p in 0.3 0.5 0.7 0.9; do
  PAR=20 bash /bip8_disk/boyu114/main_work/autoexp/20261211b/run_g.sh ${c}_p${p}_o$O $O "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]}"
done; done; done
