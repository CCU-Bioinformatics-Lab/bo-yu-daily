#!/bin/bash
# sims per line: matched depth, purity 1 (cell lines), two CN regimes (no WGD / clonal WGD)
B=/bip8_disk/boyu114/autoexp_20261211_data/bin/diplosim_cnpairs
O=/bip8_disk/boyu114/autoexp_20261211_data/explore_1/sims
declare -A COV=([H1437]=75 [H2009]=95 [HCC1395]=83 [HCC1937]=152 [HCC1954]=72)
for line in "${!COV[@]}"; do for wgd in false true; do for s in 1 2 3 4 5 6; do
  $B --n-clones 5 --n-snv 5000 --coverage ${COV[$line]} --min-tumour-purity 1.0 --max-tumour-purity 1.0 \
     --prop-pos-gained 0.5 --prop-pos-lost 0.2 --prop-pos-second-cna 0.3 --clonal-wgd $wgd \
     --read-length 20000 --snvs-per-mb 25 --seed $s --out $O/${line}_wgd${wgd}_s$s > /dev/null 2>$O/${line}_wgd${wgd}_s$s.err || echo FAIL $line $wgd $s
done; done; done
