#!/bin/bash
# 嘗試 15：gated rho。用法：precluster_gated.sh HC IN_DIR OUT_DIR S0 S1 [RHO=0.01]
set -u
HC=$1; IN=$2; OUT=$3; S0=$4; S1=$5; RHO=${6:-0.01}; mkdir -p $OUT/stage1
export HC IN OUT RHO RAYON_NUM_THREADS=4
seq $S0 $S1 | xargs -P 10 -I{} bash -c '
  [ -f $IN/in{}/data_hp.tsv ] || exit 0
  $HC run -i $IN/in{}/data_hp.tsv --precluster-binomial -o $OUT/stage1/r_s{} -d binomial -b 1 -n 10 --seed 1 > $OUT/stage1/r_s{}.log 2>&1
  n=$(grep -o "haplotype VAF \[[^]]*\]" $OUT/stage1/r_s{}.log | tr -d "[]a-zA-Z " | tr "," "\n" | awk "\$1>0.85" | wc -l)
  if [ "$n" -ge 2 ]; then echo "gate on ($n high clusters)" > $OUT/r_s{}.gate
    $HC run -i $IN/in{}/data_hp.tsv --precluster-rho $RHO -o $OUT/r_s{} -d binomial -b 1 -n 10 --seed 1 > $OUT/r_s{}.log 2>&1
    ln -sf r_s{}.precluster.tsv $OUT/clusters_s{}.tsv
  else echo "gate off ($n)" > $OUT/r_s{}.gate; ln -sf stage1/r_s{}.precluster.tsv $OUT/clusters_s{}.tsv; fi'
python3 autoexp/20261208b/score_clusters.py $IN $OUT $S0 $S1 $OUT/score.tsv > $OUT/score.txt 2>&1
echo gated done $OUT
