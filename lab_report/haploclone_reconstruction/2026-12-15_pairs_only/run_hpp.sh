#!/bin/bash
# Re-run HP+pairs (hpp) haploclone seeds 2,3 (originals in autoexp_20261212b_data/noise were deleted), same frozen binary and
# options as 2026-12-12d run.sh; seed 1 stays at feature_eval_20261212_data/pairs/s*/hpp_map. Should reproduce slide 9's majority 25.
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin; O=$D/pairsonly_20261215
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() { h=$1; s=$2; I=$D/pairs/s$s/in; W=$O/hpp/h$h/s$s; mkdir -p $W; ln -sfn $I $W/in
  [ -s $W/hpp_map.tsv ] && return
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  OMP_NUM_THREADS=1 $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $W/run_hpp -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > $W/run_hpp.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $W/run_hpp -o $W/hpp_map.tsv -t $W/hpp_map.nwk > $W/map_hpp.log 2>&1; }
export -f one; export D B O
for h in 2 3; do for s in $SEEDS; do echo $h $s; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _
echo done
