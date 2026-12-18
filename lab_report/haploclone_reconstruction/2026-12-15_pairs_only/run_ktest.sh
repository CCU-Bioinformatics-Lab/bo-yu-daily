#!/bin/bash
# Cluster-number test variants of the HP pre-clustering (2026-12-15, user: 「全都跑看看比較哪一個比較好」).
# haploclone exp/precluster-ktest (adds --precluster-alpha / --precluster-bootstraps; on 727e8a5), same 50 trees (pairs/, 20 kb, 5 SNV/Mb),
# data_hp.tsv + pairs (weight 100) for the tree, seed 1, as mpair in run_pairclust.sh. Arms:
#   k0 default (alpha 0.05, 40 bootstraps) | a10 alpha 0.10 | a20 alpha 0.20 | b200 200 bootstraps | a10b200 | bic | binom (--precluster-binomial) | binom_a10
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin/haploclone_ktest; O=$D/pairsonly_20261215/ktest
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() { arm=$1; s=$2; I=$D/pairs/s$s/in; W=$O/s$s; mkdir -p $W; ln -sfn $I $W/in; [ -s $W/${arm}_map.tsv ] && return
  case $arm in k0) X="";; a10) X="--precluster-alpha 0.10";; a20) X="--precluster-alpha 0.20";; b200) X="--precluster-bootstraps 200";;
    a10b200) X="--precluster-alpha 0.10 --precluster-bootstraps 200";; bic) X="--precluster-bic";; binom) X="--precluster-binomial";;
    binom_a10) X="--precluster-binomial --precluster-alpha 0.10";; esac
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv --pair-weight 100"
  OMP_NUM_THREADS=1 $B --hp-mode base $P run -i $I/data_hp.tsv $X -o $W/run_$arm -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_$arm.log 2>&1 &&
  $B --hp-mode base $P map -i $W/run_$arm -o $W/${arm}_map.tsv -t $W/${arm}_map.nwk > $W/map_$arm.log 2>&1; }
export -f one; export D B O
for a in k0 a10 a20 b200 a10b200 bic binom binom_a10; do for s in $SEEDS; do echo $a $s; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _
echo done
