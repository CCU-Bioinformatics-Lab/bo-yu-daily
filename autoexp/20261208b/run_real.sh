#!/bin/bash
HC=/bip8_disk/boyu114/haploclone_precluster/target/release/haploclone
B=autoexp/20261208b
for n in 3 5; do
  H=/bip8_disk/boyu114/autoexp_20261208b_data/real/c$n; mkdir -p $H
  for s in $(seq 701 740); do
    diplosim/target/release/diplosim --n-clones $n --n-snv 1000 --coverage 40 --min-tumour-purity 0.97 --max-tumour-purity 0.97 --clone-alpha 0.3 --seed $s --out $H/sim$s > /dev/null 2>&1
    python3 -I tools/diplosim_to_haploclone.py $H/sim$s $H/in$s > /dev/null 2>&1
  done
  for m in boot bic; do D=$B/run_real_${m}_c$n; mkdir -p $D; : > $D/precluster.txt; X=""; [ $m = bic ] && X="--precluster-bic"
    for s in $(seq 701 740); do
      $HC run -i $H/in$s/data_hp.tsv $X -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1
      ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv; echo $s >> $D/precluster.txt
    done; done; done
echo all done
