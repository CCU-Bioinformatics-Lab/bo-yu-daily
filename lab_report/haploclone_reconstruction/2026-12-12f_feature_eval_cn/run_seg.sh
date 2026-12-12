#!/bin/bash
# Segstate arms (2026-12-12): same CN inputs as run.sh; haploclone branch precluster-segstate-20261211c (c2b80d3 = main a4fb55f
# + --precluster-segstate, default off) with --precluster-segstate on. Arms hps (= hp + segstate), hpps (= hpp + segstate).
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  s=$1; arm=$2; W=$D/cn/s$s; I=$W/in
  [ -s $W/${arm}_map.nwk ] && return
  P=""; [ $arm = hpps ] && P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  $B/haploclone_seg --hp-mode base $P run -i $I/data_hp.tsv --precluster-segstate -o $W/run_$arm -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_$arm.log 2>&1 &&
  $B/haploclone_seg --hp-mode base $P map -i $W/run_$arm -o $W/${arm}_map.tsv -t $W/${arm}_map.nwk > $W/map_$arm.log 2>&1
}
export -f one; export D B OMP_NUM_THREADS=1
for s in $SEEDS; do for a in hps hpps; do echo $s $a; done; done | xargs -P 40 -n 2 bash -c 'one "$@"' _
echo done
