#!/bin/bash
# Balanced set (user 2026-12-12): 25 linear + 25 branching trees from the same random generator (no CCF limits), chosen as the
# first 25 seeds of each shape in seed order. Seeds 1-50 already run; adds branching seeds 51 60 63 71 72 75 77 (arms nohp, hp).
set -u
source <(sed -n '/^one()/,/^}/p' run.sh)
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin; R=/bip8_disk/boyu114/main_work
export D B R OMP_NUM_THREADS=1; export -f one
for s in 51 60 63 71 72 75 77; do echo $s hp; done | xargs -P 7 -n 2 bash -c 'one "$@"' _
for s in 51 60 63 71 72 75 77; do echo $s nohp; done | xargs -P 7 -n 2 bash -c 'one "$@"' _
echo done
