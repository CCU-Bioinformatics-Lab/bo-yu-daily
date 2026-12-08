#!/bin/bash
HC=/bip8_disk/boyu114/autoexp_20261208b_data/bin/haploclone_od2
B=autoexp/20261208b
P="--prop-truncal-snvs 0.5 --prop-pos-gained 0.41 --prop-pos-lost 0.563 --prop-pos-second-cna 0.75 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --gain-events gain_A,gain_B,gain_both --loss-events loss_A,loss_B,cnloh_A,cnloh_B"
for n in 3 5; do H=/bip8_disk/boyu114/autoexp_20261208b_data/subcn/c$n; mkdir -p $H
  for s in $(seq 851 870); do diplosim/target/release/diplosim --n-clones $n --n-snv 1000 --coverage 60 --min-tumour-purity 1 --max-tumour-purity 1 $P --seed $s --out $H/sim$s > $H/sim$s.log 2>&1; python3 -I tools/diplosim_to_haploclone.py $H/sim$s $H/in$s > $H/in$s.log 2>&1; done
  for m in cn nocn; do D=$B/run_subcn_${m}_c$n; mkdir -p $D; : > $D/precluster.txt; X=""; [ $m = nocn ] && X="--precluster-ignore-cn"
    for s in $(seq 851 870); do [ -f $H/in$s/data_hp.tsv ] || continue; $HC run -i $H/in$s/data_hp.tsv $X -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1; ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv; echo $s >> $D/precluster.txt; done; done; done
echo all done
