#!/bin/bash
# M5: pairsplit.py (M4 + cluster splitting) on each seed's HP pre-clustering, then haploclone -c + pairs. usage: run_ps.sh <cfg> ps
# usage: run_pa.sh <cfg> <arm: pa | pa0>   (pa0 = same classification EM without pairs; control)
set -u
C=$1; ARM=$2
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  s=$1; hs=$2; W=$N/g1/$C/s$s; I=$W/in; O=$W/$ARM/h$hs; mkdir -p $O
  X=""; [ $ARM = pa0 ] && X="--no-pairs"
  python3 $R/m5/pairsplit.py $I/data_hp.tsv $I/pairs.tsv $W/hpp/h$hs/run.precluster.tsv $O/clusters.tsv > $O/pa.log 2>&1 &&
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv" &&
  $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -c $O/clusters.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1 &&
  $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1
}
export -f one; export C ARM N B R OMP_NUM_THREADS=1
for hs in 1 2 3; do for s in $SEEDS; do echo $s $hs; done; done | xargs -P 25 -n 2 bash -c 'one "$@"' _
echo done
