#!/usr/bin/env bash
# COLO829 real per-SNV HP table (same method as autoexp/20261210/bulk). Run from repo root after prep_colo829.py.
set -euo pipefail
D=autoexp/20261210b/bulk; W=/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/work/COLO829
for c in 1 2 3 4 5 6 7 X 8 9 11 10 12 13 14 15 16 17 18 20 19 22 21; do echo chr$c; done \
  | xargs -P 12 -I{} bash -c "python3 $D/worker_colo829.py COLO829 {} > $W/{}.log 2>&1 && echo done {} \$(date +%T) || { echo FAIL {}; exit 255; }"
python3 $D/merge.py COLO829
