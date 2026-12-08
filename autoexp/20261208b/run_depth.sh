#!/bin/bash
# attempt 15: 5-clone trees at depth 40/60/120 for alpha 1 and 0.3, Rust bootstrap pre-clustering
HC=/bip8_disk/boyu114/haploclone_precluster/target/release/haploclone
B=autoexp/20261208b
for a in 1 0.3; do for cov in 40 60 120; do
  H=/bip8_disk/boyu114/autoexp_20261208b_data/depth/a${a}_d${cov}; D=$B/run_depth_a${a}_d${cov}; mkdir -p $H $D; : > $D/precluster.txt
  for s in $(seq 601 620); do
    diplosim/target/release/diplosim --n-clones 5 --n-snv 1000 --coverage $cov --min-tumour-purity 1 --max-tumour-purity 1 --clone-alpha $a --seed $s --out $H/sim$s > /dev/null 2>&1
    python3 -I tools/diplosim_to_haploclone.py $H/sim$s $H/in$s > /dev/null 2>&1
    $HC run -i $H/in$s/data_hp.tsv -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1
    ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv; echo $s >> $D/precluster.txt
  done; done; done
echo all done
