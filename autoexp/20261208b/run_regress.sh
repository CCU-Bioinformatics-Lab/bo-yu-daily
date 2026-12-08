#!/bin/bash
# regression check after the unphased-SNV fix: Rust default on the 1+1 sets and the CNA sets
HC=/bip8_disk/boyu114/autoexp_20261208b_data/bin/haploclone_od
B=autoexp/20261208b
run_set () { D=$B/run_reg${TAG}_$1; IN=$2; mkdir -p $D; : > $D/precluster.txt
  for s in $(seq $3 $4); do [ -f $IN/in$s/data_hp.tsv ] || continue
    $HC run -i $IN/in$s/data_hp.tsv $EXTRA -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1
    ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv; echo $s >> $D/precluster.txt; done; }
run_set c5 /bip8_disk/boyu114/autoexp_20261208_holdout/work5 201 220
run_set h5 /bip8_disk/boyu114/autoexp_20261208b_data/work5_hold 401 440
run_set c3t /bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work 1 20
run_set c3h /bip8_disk/boyu114/autoexp_20261208_holdout/work 101 120
for set in HG008 HCC1395; do for n in 3 5; do run_set cn_${set}_c$n /bip8_disk/boyu114/autoexp_20261208b_data/cn/${set}_c$n 801 820; done; done
echo all done
