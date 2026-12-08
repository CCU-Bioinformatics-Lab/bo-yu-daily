#!/bin/bash
HC=/bip8_disk/boyu114/autoexp_20261208b_data/bin/haploclone_od2
B=autoexp/20261208b
for m in rho bin auto; do case $m in bin) X="--precluster-binomial";; auto) X="";; rho) X="--precluster-rho 0.006";; esac
for x in "c3t 1 20" "c3h 101 120" "c5 201 220"; do set -- $x; IN=/bip8_disk/boyu114/autoexp_20261208b_data/noisy2/$1; D=$B/run_noisy2_${m}_$1; mkdir -p $D; : > $D/precluster.txt
  for s in $(seq $2 $3); do $HC run -i $IN/in$s/data_hp.tsv $X -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1; ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv; echo $s >> $D/precluster.txt; done
done; done; echo all done
