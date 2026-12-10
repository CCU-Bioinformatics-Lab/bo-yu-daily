#!/bin/bash
B=autoexp/20261209; HC=/bip8_disk/boyu114/autoexp_20261209_data/bin/haploclone_main; O=$B/run_try16; mkdir -p $O
for n in hg008 hcc1395; do for r in 0.006 0.007 0.008 0.009 0.010 0.011 0.012 0.013 0.014; do
  echo "$HC run -i /bip8_disk/boyu114/autoexp_20261208b_data/${n}_real/data_hp.tsv --precluster-rho $r -o $O/${n}_r$r -d binomial -b 1 -n 10 --seed 1 > $O/${n}_r$r.log 2>&1"; done; done | RAYON_NUM_THREADS=4 xargs -P 9 -I{} bash -c '{}'
for n in hg008 hcc1395; do for r in 0.006 0.007 0.008 0.009 0.010 0.011 0.012 0.013 0.014; do echo "$n $r $(grep -o 'haplotype VAF \[[^]]*\], sizes \[[^]]*\]' $O/${n}_r$r.log)"; done; done > $O/summary.txt
echo try16 done
