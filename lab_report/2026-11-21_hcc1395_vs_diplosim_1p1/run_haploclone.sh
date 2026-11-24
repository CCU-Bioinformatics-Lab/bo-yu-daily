#!/usr/bin/env bash
# Run haploclone (base and A1) on HCC1395 1+1 SNVs, several seeds in parallel.
# Usage: bash run_haploclone.sh WORK_DIR "SEEDS"   (WORK_DIR/in/data.tsv and data_hp.tsv from make_haploclone_input.py)
# Drop alt=0 SNVs first with: awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="alt_counts")c=i;print;next}$c>0'
set -euo pipefail
W=$1; SEEDS=${2:-"1 2 3 4 5"}
H=/bip8_disk/boyu114/haploclone/target/release/haploclone
cd "$W"
for m in base a1; do
  d=in/data.tsv; [ $m = a1 ] && d=in/data_hp.tsv
  for h in $SEEDS; do
    ( $H --hp-mode $m run -i $d -o run_${m}_h$h -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > run_${m}_h$h.log 2>&1 \
      && $H --hp-mode $m map -i run_${m}_h$h -o run_${m}_h${h}_map.tsv -t run_${m}_h${h}_map.nwk > map_${m}_h$h.log 2>&1; echo done $m $h ) &
  done
done
wait
