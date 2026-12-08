#!/bin/bash
# attempt 26: CNA simulations (12-07 HG008 / HCC1395 CNA parameters), Rust pre-clustering with and without copy number
HC=/bip8_disk/boyu114/haploclone_precluster/target/release/haploclone
B=autoexp/20261208b
declare -A P
P[HG008]="--prop-truncal-snvs 0.5 --prop-pos-gained 0.019 --prop-pos-lost 0.547 --prop-pos-second-cna 0 --gain-events gain_A,gain_B,gain_both --loss-events loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_A,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,loss_B,cnloh_A,cnloh_B"
P[HCC1395]="--prop-truncal-snvs 0.5 --prop-pos-gained 0.41 --prop-pos-lost 0.563 --prop-pos-second-cna 0.75 --gain-events gain_A,gain_B,gain_both --loss-events loss_A,loss_B,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_A,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B,cnloh_B"
for set in HG008 HCC1395; do for n in 3 5; do
  H=/bip8_disk/boyu114/autoexp_20261208b_data/cn/${set}_c$n; mkdir -p $H
  for s in $(seq 801 820); do
    diplosim/target/release/diplosim --n-clones $n --n-snv 1000 --coverage 60 --min-tumour-purity 1 --max-tumour-purity 1 ${P[$set]} --seed $s --out $H/sim$s > $H/sim$s.log 2>&1
    python3 -I tools/diplosim_to_haploclone.py $H/sim$s $H/in$s > $H/in$s.log 2>&1
  done
  for m in cn nocn; do D=$B/run_cn_${m}_${set}_c$n; mkdir -p $D; : > $D/precluster.txt; X=""; [ $m = nocn ] && X="--precluster-ignore-cn"
    for s in $(seq 801 820); do
      [ -f $H/in$s/data_hp.tsv ] || continue
      $HC run -i $H/in$s/data_hp.tsv $X -o $D/r_s$s -d binomial -b 1 -n 10 --seed 1 > $D/r_s$s.log 2>&1
      ln -sf r_s$s.precluster.tsv $D/clusters_s$s.tsv; echo $s >> $D/precluster.txt
    done; done; done; done
echo all done
