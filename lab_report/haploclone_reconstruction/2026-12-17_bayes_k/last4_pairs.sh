#!/bin/bash
# The 4 trees still short of a clone, frozen pipeline (alt>=2, --precluster-min-alt 2, pair_rule.py COST 10) on other read settings
# of the same true trees. usage: bash last4_pairs.sh > last4_pairs.txt   (setting seed K_HP K_with_rule; truth 3)
D=/bip8_disk/boyu114/feature_eval_20261212_data; cd "$(dirname "$0")"
for set in r25k dense; do for s in 4 24 28 30; do I=$D/pairsonly_20261215/$set/s$s/in; W=$D/bayesk_20261217/last4/$set/s$s; mkdir -p $W
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="alt_counts")c=i; print; next} $c>=2' $I/data_hp.tsv > $W/data_hp.alt2.tsv
  OMP_NUM_THREADS=8 $D/bin/haploclone_minalt --hp-mode base run -i $W/data_hp.alt2.tsv -o $W/run_m2 --precluster-min-alt 2 -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/log 2>&1
  echo "$set $s $(python3 pair_rule.py $I $W/data_hp.alt2.tsv $W/run_m2.precluster.tsv)"
done; done
