#!/bin/bash
HC=/bip8_disk/boyu114/autoexp_20261208b_data/bin/haploclone_fraccn
B=autoexp/20261208b
for n in 3 5; do H=/bip8_disk/boyu114/autoexp_20261208b_data/subcn/c$n; R=/bip8_disk/boyu114/autoexp_20261208b_data/subcn_fraccn/c$n; D=$B/run_subcn_fraccn_c$n; mkdir -p $R $D
  for s in $(seq 851 870); do [ -f $H/sim$s/diplosim.tsv ] || continue
    python3 -I $B/diplosim_to_haploclone_fraccn.py $H/sim$s $R/in$s > /dev/null 2>&1
    $HC run -i $R/in$s/data_hp.tsv -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1; ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv
  done; done; echo all done
