#!/bin/bash
# Extra haploclone seeds 4 and 5 for arms hpp and pa on tuning c100d25, holdout 1 and holdout 2 (verification found seeds 1 and 2
# give the same MAP tree in 150/150 holdout trees, so "majority of 1-3" ~ seed 1).
set -u
N=/bip8_disk/boyu114/autoexp_20261212b_data; B=$N/bin; R=/bip8_disk/boyu114/main_work/autoexp/20261212b
TUNE="1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77"
one() {
  W=$1; arm=$2; hs=$3; I=$W/in; O=$W/$arm/h$hs; mkdir -p $O
  P="--pairs $I/pairs.tsv --hp-data $I/data_hp.tsv --segments $I/segments.tsv"
  if [ $arm = hpp ]; then
    $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1
  else
    cp $W/pa/h1/clusters.tsv $O/clusters.tsv &&
    $B/haploclone_main --hp-mode base $P run -i $I/data_hp.tsv -c $O/clusters.tsv -o $O/run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $hs > $O/run.log 2>&1
  fi && $B/haploclone_main --hp-mode base $P map -i $O/run -o $O/map.tsv -t $O/map.nwk > $O/map.log 2>&1
}
export -f one; export N B R OMP_NUM_THREADS=1
{ for s in $TUNE; do echo $N/g1/c100d25/s$s; done
  for s in $(cat $R/hold/lin.txt $R/hold/br.txt); do echo $N/hold/c100d25/s$s; done
  for s in $(cat $R/hold/lin2.txt $R/hold/br2.txt); do echo $N/hold2/c100d25/s$s; done; } |
while read W; do for a in hpp pa; do for h in 4 5; do echo $W $a $h; done; done; done | xargs -P 25 -n 3 bash -c 'one "$@"' _
echo done
