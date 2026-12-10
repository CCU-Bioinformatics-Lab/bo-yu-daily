#!/bin/bash
D=/bip8_disk/boyu114/autoexp_20261209_data; DS=$D/bin/diplosim_leak
for r in 0.012 0.017 0.020 0.024 0.028; do I=$D/calib_r$r; mkdir -p $I
  for s in $(seq 951 970); do $DS --n-clones 3 --n-snv 1000 --coverage 52 --min-tumour-purity 1 --max-tumour-purity 1 --hp-rho $r --hp-ref-leak 0.023 --seed $s --out $I/sim$s > /dev/null 2>&1
    python3 -I tools/diplosim_to_haploclone.py $I/sim$s $I/in$s > /dev/null 2>&1; done; done
echo try22 gen done
