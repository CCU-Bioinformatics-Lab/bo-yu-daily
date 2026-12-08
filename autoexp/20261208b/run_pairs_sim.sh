#!/bin/bash
# attempt 35: simulations with read co-occurrence (read length 30 kb, 20 SNVs/Mb ~ HG008 pair density) + Rust pre-clustering
HC=/bip8_disk/boyu114/autoexp_20261208b_data/bin/haploclone_od2
B=autoexp/20261208b
mk () { name=$1; n=$2; a=$3; b=$4; H=/bip8_disk/boyu114/autoexp_20261208b_data/pairs/$name; D=$B/run_pairs_$name; mkdir -p $H $D; : > $D/precluster.txt
  for s in $(seq $a $b); do
    diplosim/target/release/diplosim --n-clones $n --n-snv 1000 --coverage 60 --min-tumour-purity 1 --max-tumour-purity 1 --read-length 30000 --snvs-per-mb 20 --seed $s --out $H/sim$s > $H/sim$s.log 2>&1
    python3 -I tools/diplosim_to_haploclone.py $H/sim$s $H/in$s > $H/in$s.log 2>&1
    $HC run -i $H/in$s/data_hp.tsv -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1
    ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv; echo $s >> $D/precluster.txt
  done; }
mk c3 3 1 20; mk c5 5 201 220; mk h5 5 401 440
echo all done
