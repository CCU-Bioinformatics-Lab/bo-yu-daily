#!/bin/bash
# subclonal CNA 組：保留 seed 871–890 產生；調參 851–870 沿用上一輪 sim；三種 CN 取整轉檔
set -u
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; OLD=/bip8_disk/boyu114/autoexp_20261208b_data/subcn
DS=$D/bin/diplosim_main
P="--prop-truncal-snvs 0.5 --prop-pos-gained 0.41 --prop-pos-lost 0.563 --prop-pos-second-cna 0.75 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --gain-events gain_A,gain_B,gain_both --loss-events loss_A,loss_B,cnloh_A,cnloh_B"
for n in 3 5; do
  mkdir -p $D/subcn/c$n
  for s in $(seq 871 890); do $DS --n-clones $n --n-snv 1000 --coverage 60 --min-tumour-purity 1 --max-tumour-purity 1 $P --seed $s --out $D/subcn/c$n/sim$s > $D/subcn/c$n/sim$s.log 2>&1; done
  for m in floor ceil round; do mkdir -p $D/subcn_$m/c$n
    for s in $(seq 851 890); do S=$OLD/c$n/sim$s; [ $s -ge 871 ] && S=$D/subcn/c$n/sim$s
      CN_MODE=$m python3 $B/diplosim_to_haploclone_cnmode.py $S $D/subcn_$m/c$n/in$s > $D/subcn_$m/c$n/in$s.log 2>&1; done; done; done
echo gen done
