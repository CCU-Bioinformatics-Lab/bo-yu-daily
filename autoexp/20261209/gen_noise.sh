#!/bin/bash
# 目標 B 陽性對照：1+1、depth 40、purity 1，3／5 clone，seed 951–970；ρ ∈ {0, 0.003, 0.006, 0.01, 0.02}
set -u
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; DS=$D/bin/diplosim_main
for n in 3 5; do mkdir -p $D/clean/c$n
  for s in $(seq 951 970); do $DS --n-clones $n --n-snv 1000 --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1 --seed $s --out $D/clean/c$n/sim$s > /dev/null 2>&1
    python3 -I tools/diplosim_to_haploclone.py $D/clean/c$n/sim$s $D/clean/c$n/in$s > /dev/null 2>&1
    for r in 0 0.003 0.006 0.01 0.02; do python3 $B/add_noise.py $D/clean/c$n/in$s $D/noise_r$r/c$n/in$s $r $s; done; done; done
echo noise done
