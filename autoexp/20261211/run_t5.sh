#!/bin/bash
# Bold idea step 1 (autoexp 20261211): co-occurrence under CN with CN-contiguous loci. Read length 15 kb, 150 SNV/Mb (~1.2 pairs/SNV).
# F1 vs F2 (F1 + pairs/segments), also F0. o100 seeds; cn11, cnmod, cnloh x purity 0.5, 0.9.
declare -A CN=( [cn11]="" [cnmod]="--prop-pos-gained 0.3 --prop-pos-lost 0.1" [cnloh]="--prop-pos-gained 0.1 --prop-pos-lost 0.3 --loss-events cnloh_A,cnloh_B" )
for c in cn11 cnmod cnloh; do for p in 0.5 0.9; do
  DSIM=/bip8_disk/boyu114/autoexp_20261211_data/bin/diplosim_cn3 PAR=10 bash /bip8_disk/boyu114/main_work/autoexp/20261211/run_grid3.sh ${c}P_p${p}_o100 100 \
    "--min-tumour-purity $p --max-tumour-purity $p ${CN[$c]} --read-length 15000 --snvs-per-mb 150 --cn-contiguous" "F0 F1 F2"
done; done
