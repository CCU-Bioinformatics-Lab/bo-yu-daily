#!/bin/bash
# B1: caller-aware truncated mixture (trunc.py, alt>=2) on callable data, then haploclone -c + pairs. Arms tr (truncated), tr0 (same code
# untruncated), hpp (haploclone default pre-clustering). haploclone seeds 1 4 5 (seed 3 excluded: stuck runs, SURPRISE 6).
# usage: run_tr.sh <dir with s*/in> <out dir>
set -u
SRC=$1; OUT=$2
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  s=$1; arm=$2; hs=$3; W=$OUT/s$s; I=$SRC/s$s/in; O=$W/$arm/h$hs; mkdir -p $O; ln -sfn $I $W/in
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  if [ $arm = hpp ]; then
    $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1
  else
    X=""; [ $arm = tr0 ] && X="--untruncated"
    until [ -s $W/hpp/h1/run.precluster.tsv ]; do sleep 5; done
    python3 $R/b1/trunc.py $I/data_hp.tsv $W/hpp/h1/run.precluster.tsv $O/clusters.tsv 2 $X > $O/tr.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -c $O/clusters.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1
  fi && $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1
}
export -f one; export SRC OUT N B R OMP_NUM_THREADS=1
for s in $SEEDS; do for h in 1 4 5; do echo $s hpp $h; done; done | xargs -P 25 -n 3 bash -c 'one "$@"' _
for s in $SEEDS; do for a in tr tr0; do for h in 1 4 5; do echo $s $a $h; done; done; done | xargs -P 25 -n 3 bash -c 'one "$@"' _
echo done
