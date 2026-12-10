#!/bin/bash
# Per-line bulk sims for leak-shape variants (A3). usage: sim_lines.sh <cfg> "<diplosim flags>"   (7 lines x seeds 1-3)
# Line inputs as autoexp/20261210/bulk_eval/sim_bulk2.sh (coverage, truncal share); COLO829 cov 106 / 0.92, HG008 (rebuilt table) 0.95.
C=$1; X=$2; O=/bip8_disk/boyu114/autoexp_20261210b_data/simbulk; B=/bip8_disk/boyu114/autoexp_20261210b_data/bin/diplosim_full
for spec in HG008:50:0.95:1 HCC1395:86:0.66:2 H2009:78:0.95:3 HCC1937:142:0.51:4 H1437:64:0.88:5 COLO829:106:0.92:6; do
  IFS=: read L cov tr k <<< "$spec"
  for s in 1 2 3; do
    [ -f $O/${L}_${C}_s$s/diplosim.tsv ] && continue
    for t in 0 100 200; do
      $B --n-clones 3 --n-snv 6000 --prop-truncal-snvs $tr --coverage $cov --min-tumour-purity 1 --max-tumour-purity 1 \
         --seed $((1000*k+s+t)) --out $O/${L}_${C}_s$s $X > /dev/null 2>&1 && break
    done
  done
done
echo done $C
