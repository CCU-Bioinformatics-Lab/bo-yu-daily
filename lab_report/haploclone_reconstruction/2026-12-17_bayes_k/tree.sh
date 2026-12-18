#!/bin/bash
# Tree building on the 12-17 clustering (2026-12-18, user: only K and topology matter). Both 50-tree sets.
# Clusters fixed with -c (run_m2.precluster.tsv, alt>=2, truncated at 2); haploclone seed 1, same options as 2026-12-15_pairs_only.
# Arms: w100 = read pairs decide the shape (--pair-weight 100); w1 = pairs at weight 1; vaf = no pairs.
# usage: bash tree.sh; python3 score_tree.py > summary_tree.txt
set -u
cd "$(dirname "$0")"
export D=/bip8_disk/boyu114/feature_eval_20261212_data
export O=$D/bayesk_20261217
one() { arm=$1; set=$2; s=$3
  if [ $set = fresh ]; then W=$O/fresh/s$s; I=$W/in; else W=$O/s$s; I=$D/pairs/s$s/in; fi
  T=$W/tree; mkdir -p $T; [ -s $T/$arm.tsv ] && return
  awk -F'\t' 'NR==FNR{k[$1]=1;next} FNR==1{for(i=1;i<=NF;i++){if($i=="mutation_i")a=i;if($i=="mutation_j")b=i};print;next} ($a in k)&&($b in k)' $W/data_hp.alt2.tsv $I/pairs.tsv > $T/pairs.$arm.tsv
  P="--pairs $T/pairs.$arm.tsv --hp-data $W/data_hp.alt2.tsv --segments $I/segments.tsv"
  case $arm in w100) P="$P --pair-weight 100";; vaf) P="";; esac
  OMP_NUM_THREADS=1 $D/bin/haploclone_main --hp-mode base $P run -i $W/data_hp.alt2.tsv -c $W/run_m2.precluster.tsv -o $T/run_$arm -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $T/run_$arm.log 2>&1 &&
  $D/bin/haploclone_main --hp-mode base $P map -i $T/run_$arm -o $T/$arm.tsv -t $T/$arm.nwk > $T/map_$arm.log 2>&1 || echo "FAIL $arm $set $s"; }
export -f one
for a in w100 w1 vaf; do
  for s in $(cut -d' ' -f1 result_minalt.txt | grep -E '^[0-9]+$'); do echo $a old $s; done
  for s in $(cat fresh_seeds.txt); do echo $a fresh $s; done
done | xargs -P 20 -n 3 bash -c 'one "$@"' _
echo done
