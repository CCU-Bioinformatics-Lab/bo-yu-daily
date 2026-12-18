#!/bin/bash
# Control for last4_pairs.sh: frozen pipeline on all 50 trees for both read settings. usage: bash dense50.sh > result_<set>.txt via $1
export D=/bip8_disk/boyu114/feature_eval_20261212_data set=$1; cd "$(dirname "$0")"
one(){ s=$1; I=$D/pairsonly_20261215/$set/s$s/in; W=$D/bayesk_20261217/last4/$set/s$s; mkdir -p $W
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="alt_counts")c=i; print; next} $c>=2' $I/data_hp.tsv > $W/data_hp.alt2.tsv
  [ -s $W/run_m2.precluster.tsv ] || OMP_NUM_THREADS=4 RAYON_NUM_THREADS=4 $D/bin/haploclone_minalt --hp-mode base run -i $W/data_hp.alt2.tsv -o $W/run_m2 --precluster-min-alt 2 -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/log 2>&1
  echo "$s $(python3 pair_rule.py $I $W/data_hp.alt2.tsv $W/run_m2.precluster.tsv)"; }
export -f one
cut -d' ' -f1 result_minalt.txt | grep -E '^[0-9]+$' | xargs -P 18 -I{} bash -c 'one {}'
