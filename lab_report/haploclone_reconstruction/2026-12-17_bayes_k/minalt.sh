#!/bin/bash
# Truncation fix (user 2026-12-17: 「做 haploclone 的截斷修正」): haploclone branch precluster-minalt-20261217,
# --precluster-min-alt 2 (fit SNVs with own-HP alt >= 2, likelihood truncated at 2). Same alt>=2 inputs as filt.sh.
set -u
cd "$(dirname "$0")"
D=/bip8_disk/boyu114/feature_eval_20261212_data; O=$D/bayesk_20261217
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
for s in $SEEDS; do W=$O/s$s
  OMP_NUM_THREADS=8 $D/bin/haploclone_minalt --hp-mode base run -i $W/data_hp.alt2.tsv -o $W/run_m2 --precluster-min-alt 2 -d binomial -b 1 -n 1 --num-chains 1 --seed 1 > $W/run_m2.log 2>&1
  echo "$s $(tail -n +2 $W/run_m2.precluster.tsv | cut -f3 | sort -u | wc -l)"
done > result_minalt.txt
echo done
