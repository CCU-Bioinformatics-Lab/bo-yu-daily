#!/bin/bash
# Pairs in the clustering at a dense setting (2026-12-15, user: 「跑更密的 SNV 設定看 pair 分群有沒有幫助」).
# Same 50 seeds and params as pairs/ (3 clones, 1000 SNV, purity 1, 40x), but --read-length 100000 --snvs-per-mb 25
# (the dense setting of 2026-12-12g). Binary haploclone_anchored (exp/precluster-pairs-anchored 727e8a5), seed 1, pair weight 100.
#   mpair = HP clustering only; ppc = --precluster-pairs; pps = --precluster-pairs-split; pan = --precluster-pairs-anchored
set -u
D=/bip8_disk/boyu114/feature_eval_20261212_data; B=$D/bin; O=$D/pairsonly_20261215/dense; R=/bip8_disk/boyu114/main_work
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
sim() { s=$1; W=$O/s$s; mkdir -p $W; [ -s $W/in/pairs.tsv ] || { $B/diplosim_main --n-clones 3 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 100000 --snvs-per-mb 25 --seed $s --out $W/sim > /dev/null 2>&1 && python3 -I $R/tools/diplosim_to_haploclone.py $W/sim $W/in > /dev/null; }; }
one() { arm=$1; s=$2; W=$O/s$s; I=$W/in; [ -s $W/${arm}_map.tsv ] && return
  case $arm in mpair) X="";; ppc) X="--precluster-pairs";; pps) X="--precluster-pairs-split";; pan) X="--precluster-pairs-anchored";; esac
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv --pair-weight 100"
  OMP_NUM_THREADS=1 $B/haploclone_anchored --hp-mode base $P run -i $I/data_hp.tsv $X -o $W/run_$arm -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $W/run_$arm.log 2>&1 &&
  $B/haploclone_anchored --hp-mode base $P map -i $W/run_$arm -o $W/${arm}_map.tsv -t $W/${arm}_map.nwk > $W/map_$arm.log 2>&1; }
export -f sim one; export D B O R
echo $SEEDS | tr ' ' '\n' | xargs -P 25 -I{} bash -c 'sim {}'
for a in mpair ppc pps pan; do for s in $SEEDS; do echo $a $s; done; done | xargs -P 50 -n 2 bash -c 'one "$@"' _
echo done
