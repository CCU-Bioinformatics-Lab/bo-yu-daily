#!/bin/bash
B=autoexp/20261209; D=/bip8_disk/boyu114/autoexp_20261209_data; HC=$D/bin/haploclone_main; O=$B/run_try16b; mkdir -p $O
for r in 0.006 0.012; do for s in $(seq 951 960); do for g in 0.006 0.007 0.008 0.009 0.010 0.011 0.012 0.013 0.014; do
  echo "$HC run -i $D/leak_r$r/c3/in$s/data_hp.tsv --precluster-rho $g -o $O/l${r}_s${s}_g$g -d binomial -b 1 -n 10 --seed 1 > $O/l${r}_s${s}_g$g.log 2>&1"; done; done; done | RAYON_NUM_THREADS=2 xargs -P 30 -I{} bash -c '{}'
echo try16b done
