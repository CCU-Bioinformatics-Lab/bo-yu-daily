#!/bin/bash
# 嘗試 13：trunk-anchored rho。用法：precluster_trunkrho.sh HC IN_DIR OUT_DIR S0 S1
set -u
HC=$1; IN=$2; OUT=$3; S0=$4; S1=$5; mkdir -p $OUT/stage1
export HC IN OUT RAYON_NUM_THREADS=4
seq $S0 $S1 | xargs -P 10 -I{} bash -c '
  [ -f $IN/in{}/data_hp.tsv ] || exit 0
  $HC run -i $IN/in{}/data_hp.tsv --precluster-rho 0.03 -o $OUT/stage1/r_s{} -d binomial -b 1 -n 10 --seed 1 > $OUT/stage1/r_s{}.log 2>&1
  rho=$(python3 autoexp/20261209/trunk_rho.py $IN/in{}/data_hp.tsv $OUT/stage1/r_s{}.precluster.tsv $OUT/stage1/r_s{}.log)
  echo "trunk rho $rho" > $OUT/r_s{}.rho
  $HC run -i $IN/in{}/data_hp.tsv --precluster-rho $rho -o $OUT/r_s{} -d binomial -b 1 -n 10 --seed 1 > $OUT/r_s{}.log 2>&1
  ln -sf r_s{}.precluster.tsv $OUT/clusters_s{}.tsv'
python3 autoexp/20261208b/score_clusters.py $IN $OUT $S0 $S1 $OUT/score.tsv > $OUT/score.txt 2>&1
echo trunkrho done $OUT
