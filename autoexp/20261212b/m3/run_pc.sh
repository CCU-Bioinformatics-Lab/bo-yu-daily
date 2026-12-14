#!/bin/bash
# M3 (2026-12-12b): pre-clustering option variants (existing haploclone flags), HP + pairs, 50 tuning trees x seeds 1-3.
# usage: run_pc.sh <name> "<extra haploclone global flags>"
set -u
NAME=$1; EXTRA=$2
D=/bip8_disk/boyu114/feature_eval_20261212_data/pairs; N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  s=$1; hs=$2; I=$D/s$s/in; W=$N/m3/$NAME/h$hs/s$s; mkdir -p $W; ln -sfn $I $W/in
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_main --hp-mode base $P run $EXTRA -i $I/data_hp.tsv -o $W/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $W/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $W/run -o $W/hpp_map.tsv -t $W/hpp_map.nwk > $W/map.log 2>&1
}
export -f one; export D N B NAME EXTRA OMP_NUM_THREADS=1
for hs in 1 2 3; do for s in $SEEDS; do echo $s $hs; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _
echo done
