#!/bin/bash
# Existing joint VAF + read-pair likelihood (SC4, autoexp/20261213b/sc4/sc4.py, unchanged) on the fixed 50 trees.
# Arms: raw = all SNVs with alt >= 1 (SC4's own zero-truncated model); alt2 = the alt>=2 inputs of filt.sh (truncation mis-specified).
# usage: bash sc4_50.sh > sc4_50.log; python3 score_sc4_50.py > summary_sc4_50.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export D=/bip8_disk/boyu114/feature_eval_20261212_data; cd "$(dirname "$0")"
one(){ a=$1; s=$2; W=$D/bayesk_20261217/sc4/$a/s$s; mkdir -p $W/in; I=$D/pairs/s$s/in
  if [ $a = alt2 ]; then T=2; else T=1; fi
  awk -F'\t' -v t=$T 'NR==1{for(i=1;i<=NF;i++){if($i=="snv_hp")h=i;if($i=="alt_hp1")x=i;if($i=="alt_hp2")y=i};print;next} {v=($h=="HP1")?$x:($h=="HP2")?$y:0} v>=t' $I/data_hp.tsv > $W/in/data_hp.tsv
  ln -sf $I/pairs.tsv $W/in/pairs.tsv
  python3 /bip8_disk/boyu114/main_work/autoexp/20261213b/sc4/sc4.py $W 0 2>&1 | tail -1; }
export -f one
for a in raw alt2; do for s in $(cut -d' ' -f1 result_minalt.txt | grep -E '^[0-9]+$'); do echo $a $s; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _
