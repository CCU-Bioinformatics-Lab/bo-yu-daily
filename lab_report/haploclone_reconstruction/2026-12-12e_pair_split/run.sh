#!/bin/bash
# Pair-split prototype (2026-12-12): split haploclone's HP pre-clusters with read-pair evidence (split_pairs.py), then run
# haploclone with the split cluster file + read pairs (-c, --pairs). Same 50 trees and inputs as feature check 2.
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin; H=/bip8_disk/boyu114/main_work/lab_report/haploclone_reconstruction/2026-12-12e_pair_split
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  s=$1; W=$D/pairs/s$s; I=$W/in
  python3 $H/split_pairs.py $W/run_hpp.precluster.tsv $I/data_hp.tsv $I/pairs.tsv $W/split.tsv > $W/split.log
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  [ -s $W/hps_map.nwk ] || { $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -c $W/split.tsv -o $W/run_hps -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_hps.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P map -i $W/run_hps -o $W/hps_map.tsv -t $W/hps_map.nwk > $W/map_hps.log 2>&1; }
}
export -f one; export D B H OMP_NUM_THREADS=1
echo $SEEDS | tr ' ' '\n' | xargs -P 25 -I{} bash -c 'one {}'
echo done
