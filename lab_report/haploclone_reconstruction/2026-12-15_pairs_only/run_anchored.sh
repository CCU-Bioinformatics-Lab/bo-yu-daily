#!/bin/bash
# Anchored pair refinement (2026-12-15, user: 「好幫我試看看」): haploclone exp/precluster-pairs-anchored (on main 4f85f67).
# pan = --precluster-pairs-anchored: rates fixed from the HP clustering, only SNVs with a read pair may move. Same output dir as run_pairclust.sh.
# haploclone main 4f85f67 (has --precluster-pairs / --precluster-pairs-split), seed 1, same 50 trees.
# All arms: data_hp.tsv input (automatic HP pre-clustering) + --pairs, pair weight 100 (tree as in fpair).
#   mpair = no pair clustering (control: should match fpair 26 if HP pre-clustering is unchanged)
#   ppc   = + --precluster-pairs        (pairs refine which cluster each SNV goes to, K fixed)
#   pps   = + --precluster-pairs-split  (refine + split clusters)
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin/haploclone_anchored; O=$D/pairsonly_20261215/pairclust
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() { arm=$1; s=$2; I=$D/pairs/s$s/in; W=$O/s$s; mkdir -p $W; [ -s $W/${arm}_map.tsv ] && return
  case $arm in mpair) X="";; pan) X="--precluster-pairs-anchored";; esac
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv --pair-weight 100"
  OMP_NUM_THREADS=1 $B --hp-mode base $P run -i $I/data_hp.tsv $X -o $W/run_$arm -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_$arm.log 2>&1 &&
  $B --hp-mode base $P map -i $W/run_$arm -o $W/${arm}_map.tsv -t $W/${arm}_map.nwk > $W/map_$arm.log 2>&1; }
export -f one; export D B O
for a in pan; do for s in $SEEDS; do echo $a $s; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _
echo done
