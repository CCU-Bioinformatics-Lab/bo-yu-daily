#!/bin/bash
B=autoexp/20261209; R=/bip8_disk/boyu114/autoexp_20261208b_data; HC=/bip8_disk/boyu114/autoexp_20261209_data/bin/haploclone_main; O=$B/run_try21; mkdir -p $O
export RAYON_NUM_THREADS=8
run() { name=$1; shift; $HC run "$@" -o $O/$name -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $O/$name.log 2>&1; $HC map -i $O/$name -o $O/${name}_map.tsv -t $O/${name}_map.nwk >> $O/$name.log 2>&1; }
for r in 0.01 0.02; do
  run hg008_r$r -i $R/hg008_real/data_hp.tsv --precluster-rho $r &
  run hg008c4_r$r -i $R/hg008_real/data_hp.tsv --precluster-rho $r --pairs $R/hg008_real/pairs_dedup.tsv --segments $R/hg008_real/segments.tsv --hp-data $R/hg008_real/data_hp_seg.tsv &
  run hcc1395_r$r -i $R/hcc1395_real/data_hp.tsv --precluster-rho $r &
done; wait
echo try21 done
