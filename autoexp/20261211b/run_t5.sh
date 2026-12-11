#!/bin/bash
# T5: majority-state integer CN (convert3.py) instead of ceil of bulk mean; subclonal-CN scenarios, o100 (tuning).
B=/bip8_disk/boyu114/main_work/autoexp/20261211b
declare -A CN=( [submod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5"
  [subloh]="--prop-pos-gained 0.1 --prop-pos-lost 0.3 --loss-events cnloh_A,cnloh_B --prop-gained-truncal 0.5 --prop-lost-truncal 0.5"
  [subwgd]="--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --subclonal-wgd true" )
for c in subwgd submod subloh; do for p in 0.3 0.5 0.7 0.9; do
  CONV=$B/convert3.py GRID=t5 PAR=10 bash $B/run_g4.sh ${c}_p${p}_o100 100 "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]}" "F0b F1 F0m2 F1m2"
done; done
