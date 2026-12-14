#!/bin/bash
# Callable (alt >= 2) copy of a G1 config: <cfg>c, arms hpp and pa (seeds 1-3).  usage: run_callable_cfg.sh <cfg>
set -u
C=$1; CC=${1}c
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
SEEDS="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
prep() { s=$1; W=$N/g1/$CC/s$s; mkdir -p $W; python3 $R/v1/filter_callable.py $N/g1/$C/s$s/in $W/in 2 > $W/filter.log; }
one() {
  s=$1; arm=$2; hs=$3; W=$N/g1/$CC/s$s; I=$W/in; O=$W/$arm/h$hs; mkdir -p $O
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  if [ $arm = hpp ]; then
    $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1
  else
    python3 $R/m4/pairassign.py $I/data_hp.tsv $I/pairs.tsv $W/hpp/h$hs/run.precluster.tsv $O/clusters.tsv > $O/pa.log 2>&1 &&
    $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -c $O/clusters.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1
  fi && $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1
}
export -f prep one; export C CC N B R OMP_NUM_THREADS=1
echo $SEEDS | tr ' ' '\n' | xargs -P 50 -I{} bash -c 'prep {}'
for s in $SEEDS; do for h in 1 2 3; do echo $s hpp $h; done; done | xargs -P 50 -n 3 bash -c 'one "$@"' _
for s in $SEEDS; do for h in 1 2 3; do echo $s pa $h; done; done | xargs -P 50 -n 3 bash -c 'one "$@"' _
echo done
