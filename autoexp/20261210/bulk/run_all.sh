#!/usr/bin/env bash
# Run from repo root: bash autoexp/20261210/bulk/run_all.sh [LINES...]   (12 parallel workers, ~2 processes each)
set -euo pipefail
LINES=${*:-"HCC1395 HCC1937 HCC1954 H1437 H2009"}
D=autoexp/20261210/bulk
for L in $LINES; do [ -e /bip8_disk/boyu114/autoexp_20261210_data/real/bulk/work/$L/chr1.sites.tsv ] || python3 $D/prep.py $L; done
for c in 1 2 3 4 5 6 7 X 8 9 11 10 12 13 14 15 16 17 18 20 19 22 21; do for L in $LINES; do echo "$L chr$c"; done; done \
  | xargs -P 12 -L 1 bash -c 'python3 '$D'/worker.py $0 $1 > /bip8_disk/boyu114/autoexp_20261210_data/real/bulk/work/$0/$1.log 2>&1 && echo done $0 $1 $(date +%T) || { echo FAIL $0 $1; exit 255; }'
python3 $D/merge.py $LINES
