#!/bin/bash
# Rust haploclone (branch precluster-boot) pre-clustering on all tree sets; trees one by one (each uses up to 16 threads).
HC=/bip8_disk/boyu114/haploclone_precluster/target/release/haploclone
B=autoexp/20261208b
run_set () { D=$B/run_rust${TAG}_$1; IN=$2; mkdir -p $D; : > $D/precluster.txt
  for s in $(seq $3 $4); do t0=$(date +%s.%N)
    $HC run -i $IN/in$s/data_hp.tsv $EXTRA -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1
    ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv
    echo "$s $(grep -o 'pre-clustering: [0-9]* clusters, haplotype VAF \[[^]]*\]' $D/r_s$s.log) secs $(echo "$(date +%s.%N)-$t0" | bc)" >> $D/precluster.txt
  done; }
run_set c5 /bip8_disk/boyu114/autoexp_20261208_holdout/work5 201 220
run_set c3t /bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work 1 20
run_set c3h /bip8_disk/boyu114/autoexp_20261208_holdout/work 101 120
run_set h5 /bip8_disk/boyu114/autoexp_20261208b_data/work5_hold 401 440
run_set a03 /bip8_disk/boyu114/autoexp_20261208b_data/work5_a03 501 540
echo all done
