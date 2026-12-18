#!/bin/bash
# Slide 9 follow-up (2026-12-15, user: "預先分群，然後只看 read-pair"; picked "HP 分群＋只靠配對排樹").
# Same 50 trees, inputs, frozen binary and options as feature check 2 (2026-12-12d hpp arm), haploclone seed 1,
# but --pair-weight $PW so the tree shape is decided almost only by the read pairs (haploclone has no switch to drop VAF).
# usage: bash run.sh [pair weight, default 100]
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin; PW=${1:-100}; O=$D/pairsonly_20261215/pw$PW
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() { s=$1; I=$D/pairs/s$s/in; W=$O/s$s; mkdir -p $W; ln -sfn $I $W/in
  [ -s $W/hppw_map.tsv ] && return
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv --pair-weight $PW"
  OMP_NUM_THREADS=1 $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $W/run_hppw -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_hppw.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $W/run_hppw -o $W/hppw_map.tsv -t $W/hppw_map.nwk > $W/map_hppw.log 2>&1; }
export -f one; export D B O PW
for s in $SEEDS; do echo $s; done | xargs -P 50 -n 1 bash -c 'one "$@"' _
echo done
