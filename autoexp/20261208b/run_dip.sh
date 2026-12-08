#!/bin/bash
HC=/bip8_disk/boyu114/autoexp_20261208b_data/bin/haploclone_od3
B=autoexp/20261208b
run () { D=$B/run_dip_$1; IN=$2; mkdir -p $D; : > $D/precluster.txt
  for s in $(seq $3 $4); do [ -f $IN/in$s/data_hp.tsv ] || continue; $HC run -i $IN/in$s/data_hp.tsv --precluster-fit-diploid -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1; ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv; echo $s >> $D/precluster.txt; done; }
run subcn_c3 /bip8_disk/boyu114/autoexp_20261208b_data/subcn/c3 851 870
run subcn_c5 /bip8_disk/boyu114/autoexp_20261208b_data/subcn/c5 851 870
for set in HG008 HCC1395; do for n in 3 5; do run cn_${set}_c$n /bip8_disk/boyu114/autoexp_20261208b_data/cn/${set}_c$n 801 820; done; done
echo all done
