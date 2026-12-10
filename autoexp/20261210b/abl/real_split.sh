#!/bin/bash
# Real-data trunk split check (autoexp 20261210b): haploclone pre-clustering on 2000 random balanced SNVs per table, 3 subsamples.
D=/bip8_disk/boyu114/autoexp_20261210b_data; W=$D/real_split; mkdir -p $W; H=$D/bin/haploclone_base
P=/bip8_disk/boyu114/autoexp_20261210_data/real/bulk; Q=$D/real/bulk
declare -A T=( [HG008_old]=/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv \
  [HG008_new]=$Q/HG008.snv.tsv.gz [COLO829]=$Q/COLO829.snv.tsv.gz [HCC1395]=$P/HCC1395.snv.tsv.gz [H2009]=$P/H2009.snv.tsv.gz \
  [HCC1937]=$P/HCC1937.snv.tsv.gz [H1437]=$P/H1437.snv.tsv.gz )
for k in "${!T[@]}"; do for s in 1 2 3; do echo "$k $s ${T[$k]}"; done; done | xargs -P 5 -L 1 bash -c '
  python3 /bip8_disk/boyu114/main_work/autoexp/20261210b/abl/real_to_hp.py $2 '$W'/in_$0_$1 2000 $1 > /dev/null
  '$H' run -i '$W'/in_$0_$1/data_hp.tsv -o '$W'/r_$0_$1 -d binomial -b 1 -n 10 --seed 1 > '$W'/r_$0_$1.log 2>&1
  echo "$0 $1 $(grep -m1 "HP pre-clustering" '$W'/r_$0_$1.log | sed "s/.*clusters/clusters/; s/; wrote.*//")"'
